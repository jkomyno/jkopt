//! Before the root LP, move a variable to the boundary of a violated row.
//! Incremental activities rank moves only. Recheck candidates from scratch.

use super::{Incumbent, Problem, candidate};
use crate::Csr;
use std::borrow::Cow;

mod choices;
mod propagate;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Exchange {
    Single,
    Pair,
    Penalty,
}

// Every column score gathers these four fields together.
struct Row {
    activity: f64,
    weight: f64,
    lo: f64,
    hi: f64,
}

impl Row {
    fn violated(&self) -> bool {
        self.error(self.activity).abs() > 1e-10
    }

    fn error(&self, value: f64) -> f64 {
        value.clamp(self.lo, self.hi) - value
    }
}

struct Walk<'a> {
    p: &'a Problem,
    columns: Cow<'a, Csr<f64>>,
    x: Vec<f64>,
    integer: Cow<'a, [bool]>,
    lo: &'a [f64],
    hi: &'a [f64],
    tabu: Vec<u32>,
    step: u32,
    budget: usize,
    history: Vec<(usize, f64, f64)>,
    rows: Vec<Row>,
    // Dense set of violated rows with O(1) insertion and swap removal.
    bad: Vec<u32>,
    position: Vec<u32>,
}

impl Walk<'_> {
    fn refresh(&mut self, i: usize) {
        let pos = self.position[i] as usize;

        if self.rows[i].violated() {
            if pos == u32::MAX as usize {
                self.position[i] = self.bad.len() as u32;
                self.bad.push(i as u32);
            }
        } else if pos != u32::MAX as usize {
            self.bad.swap_remove(pos);

            if pos < self.bad.len() {
                self.position[self.bad[pos] as usize] = pos as u32;
            }
            self.position[i] = u32::MAX;
        }
    }

    fn change(&mut self, j: usize, value: f64) {
        let d = value - self.x[j];
        self.x[j] = value;

        for k in 0..self.columns.row(j).0.len() {
            let (rows, weights) = self.columns.row(j);
            let i = rows[k] as usize;
            self.rows[i].activity += d * weights[k];
            self.refresh(i);
        }
    }

    fn repair(&mut self, pinned: &[usize], stop: &impl Fn() -> bool) -> Option<()> {
        let mut state = 1u32;
        let penalty = pinned
            .first()
            .filter(|&&j| !self.integer[j])
            .map(|&j| self.p.objective()[j].abs());

        let limit = if pinned.is_empty() {
            20_000
        } else if penalty.is_some() {
            512
        } else {
            48
        };

        for _ in 0..limit {
            self.step = self.step.saturating_add(1);

            if self.bad.is_empty() {
                return Some(());
            }

            if stop() {
                return None;
            }

            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let i = self.bad[state as usize % self.bad.len()] as usize;
            let gap = self.rows[i].error(self.rows[i].activity);
            let (cols, values) = self.p.constraints().row(i);
            self.rows[i].weight = (self.rows[i].weight * 1.25).min(1e12);
            let mut best = (f64::INFINITY, f64::INFINITY);
            let mut chosen = None;

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                self.budget = self.budget.checked_sub(1)?;

                if pinned.contains(&j) {
                    continue;
                }

                let raw = gap / a;
                let delta = if !self.integer[j] {
                    raw
                } else if raw > 0. {
                    raw.ceil()
                } else {
                    raw.floor()
                };

                let value = (self.x[j] + delta).clamp(self.lo[j], self.hi[j]);
                let d = value - self.x[j];

                if d == 0. || !value.is_finite() {
                    continue;
                }

                let (rows, weights) = self.columns.row(j);

                // A cheaper assignment can require several other moves.
                // Keep repair from immediately moving the shortfall to
                // another row with an equally expensive penalty.
                if rows.len() == 1
                    && !self.integer[j]
                    && penalty.is_some_and(|price| self.p.objective()[j].abs() >= price)
                    && self.p.sense().sign() * self.p.objective()[j] * d > 0.
                {
                    continue;
                }

                if self.budget < rows.len() {
                    self.budget = 0;
                    return None;
                }
                self.budget -= rows.len();
                let mut score = 0.;

                for (&r, &v) in rows.iter().zip(weights) {
                    let row = &self.rows[r as usize];
                    let y = row.activity;
                    score += row.weight * (row.error(y + d * v).abs() - row.error(y).abs());
                }
                if self.tabu[j] > self.step && score >= 0. {
                    continue;
                }
                let key = (score, d * self.p.sense().sign() * self.p.objective()[j]);

                if key < best {
                    chosen = Some((j, value));
                    best = key;
                }
            }

            if let Some((j, value)) = chosen {
                if !pinned.is_empty() {
                    self.history.push((j, self.x[j], value - self.x[j]));
                }
                self.change(j, value);
                self.tabu[j] = self.step.saturating_add(5);
            }
        }
        None
    }

    // A pair of changes can pay for a shared setup that neither can
    // afford alone. Pin both during repair and undo the whole transaction
    // in reverse order if it fails, including repeated edits to a column.
    fn exchange(&mut self, pinned: &[usize], stop: &impl Fn() -> bool) -> bool {
        for &j in pinned {
            let value = self.target(j);
            self.history.push((j, self.x[j], value - self.x[j]));
            self.change(j, value);
        }
        let feasible = self.repair(pinned, stop).is_some();
        let change: f64 = self
            .history
            .iter()
            .map(|&(i, _, d)| self.p.objective()[i] * d)
            .sum();

        if feasible && self.p.sense().sign() * change < 0. {
            self.history.clear();
            true
        } else {
            while let Some((col, old, _)) = self.history.pop() {
                self.change(col, old);
            }
            false
        }
    }

    // Recheck on the original rows. Keep both buffers throughout
    // polishing, copying values only when the new point wins.
    fn keep(&mut self, seed: &mut Incumbent, ids: &[usize], tolerance: f64) {
        if let Some((objective, violation)) =
            super::assess_point(self.p, self.p.row_bounds(), &mut self.x, ids, tolerance)
            && self.p.sense().sign() * (objective - seed.objective) < 0.
        {
            seed.x.copy_from_slice(&self.x);
            seed.objective = objective;
            seed.violation = violation;
        }
    }

    // Spend the available slack on profitable columns. In covering
    // problems this also removes redundant choices after repair.
    fn improve(&mut self, order: &mut Vec<u32>, stop: &impl Fn() -> bool) {
        let (lo, hi) = (self.lo, self.hi);
        let cost = self.p.objective();
        let b = self.p.row_bounds();

        order.clear();
        // Keep a single buffer across passes, including the last polish.
        let nonzero = cost.iter().filter(|&&c| c != 0.).count();
        order.reserve(nonzero);
        order.extend((0..cost.len() as u32).filter(|&j| cost[j as usize] != 0.));
        order.sort_unstable_by(|&j, &k| {
            cost[k as usize]
                .abs()
                .total_cmp(&cost[j as usize].abs())
                .then(j.cmp(&k))
        });

        for &j in order.iter() {
            let j = j as usize;

            if stop() {
                break;
            }

            let sign = -(self.p.sense().sign() * cost[j]).signum();
            let mut step = if sign > 0. {
                hi[j] - self.x[j]
            } else {
                self.x[j] - lo[j]
            };

            let (rows, values) = self.columns.row(j);

            for (&i, &a) in rows.iter().zip(values) {
                let i = i as usize;
                let v = a * sign;
                let rhs = if v > 0. { b.upper()[i] } else { b.lower()[i] };
                step = step.min((rhs - self.rows[i].activity) / v);
            }
            if self.integer[j] {
                step = step.floor();
            }
            if step > 0. && step.is_finite() {
                self.change(j, self.x[j] + sign * step);
            }
        }
    }

    fn target(&self, j: usize) -> f64 {
        if self.p.sense().sign() * self.p.objective()[j] > 0. {
            self.lo[j]
        } else {
            self.hi[j]
        }
    }

    fn polish(&mut self, order: &[u32], kind: Exchange, stop: &impl Fn() -> bool) -> bool {
        let mut changed = false;
        self.budget = 500_000;
        let mut pending = None;

        for &j in order {
            let j = j as usize;

            if self.budget == 0 || stop() {
                break;
            }
            if kind != Exchange::Penalty && !self.integer[j] {
                continue;
            }
            let target = self.target(j);

            // An unbounded side has no endpoint to exchange toward.
            if target == self.x[j] || !target.is_finite() {
                continue;
            }

            if kind != Exchange::Pair {
                changed |= self.exchange(&[j], stop);
            } else if let Some(k) = pending.take() {
                changed |= self.exchange(&[k, j], stop);
            } else {
                pending = Some(j);
            }
        }
        changed
    }
}

// Estimate the main walk arrays instead of limiting each dimension.
// A column uses x, a move stamp, the integer flag and a CSR pointer.
// A row uses four doubles and two indices. The transpose stores
// one index and one double per entry. Excludes later polishing and
// propagation scratch. All row and column indices already fit u32.
fn fits(p: &Problem) -> bool {
    let bytes =
        17 * p.num_vars() as u64 + 40 * p.num_rows() as u64 + 12 * p.constraints().nnz() as u64;
    bytes <= 32 << 20
}

fn start<'a>(
    p: &'a Problem,
    ids: &[usize],
    lo: &'a [f64],
    hi: &'a [f64],
    hint: Option<&[f64]>,
    stop: &impl Fn() -> bool,
) -> Option<Walk<'a>> {
    prepare(p, ids, lo, hi, hint, None, stop)
}

fn prepare<'a>(
    p: &'a Problem,
    ids: &[usize],
    lo: &'a [f64],
    hi: &'a [f64],
    hint: Option<&[f64]>,
    projection: Option<&Projection<'a>>,
    stop: &impl Fn() -> bool,
) -> Option<Walk<'a>> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();

    if !fits(p) || stop() {
        return None;
    }

    let integer = if let Some(pass) = projection {
        Cow::Borrowed(pass.integer)
    } else {
        let mut flags = vec![false; n];

        for &j in ids {
            flags[j] = true;
        }

        Cow::Owned(flags)
    };

    let mut x = Vec::with_capacity(n);

    for j in 0..n {
        let v = hint.map_or(0., |values| values[j]);

        if !v.is_finite() {
            return None;
        }
        let v = if integer[j] { v.round() } else { v };
        x.push(v.clamp(lo[j], hi[j]));
    }

    let bounds = p.row_bounds();
    let mut violations = 0;
    let rows = (0..m)
        .map(|i| {
            let row = Row {
                activity: a.row_dot(i, &x),
                weight: 1. / a.row(i).1.iter().fold(1f64, |s, a| s.max(a.abs())),
                lo: bounds.lower()[i],
                hi: bounds.upper()[i],
            };
            violations += usize::from(row.violated());
            row
        })
        .collect();

    let mut walk = Walk {
        p,
        lo,
        hi,
        tabu: vec![0; n],
        step: 0,
        // A wide row can take more than a million coefficient
        // visits. Allow two passes over the matrix for a cold start.
        budget: if hint.is_some() {
            250_000
        } else {
            1_000_000.max(2 * a.nnz())
        },
        history: vec![],
        columns: projection
            .and_then(|pass| pass.columns)
            .map_or_else(|| Cow::Owned(a.transpose()), Cow::Borrowed),
        x,
        integer,
        rows,
        bad: Vec::with_capacity(violations),
        position: vec![u32::MAX; m],
    };

    for i in 0..m {
        walk.refresh(i);
    }
    Some(walk)
}

// Stop at the first repaired assignment. When retrying from the
// fractional root, continuous variables keep their LP values.
pub(super) fn feasible(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &[f64],
    root: Option<&[f64]>,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut walk = start(p, ids, lo, hi, root, &stop)?;
    walk.repair(&[], &stop)?;
    candidate(p, walk.x, ids, 0.)
}

// All lanes of one projection use the same domain and share a single
// coefficient-visit budget. Reuse the rounding transpose when available.
pub(super) struct Projection<'a> {
    pub(super) integer: &'a [bool],
    pub(super) columns: Option<&'a Csr<f64>>,
    pub(super) visits: &'a mut usize,
}

impl Projection<'_> {
    pub(super) fn repair(
        self,
        p: &Problem,
        ids: &[usize],
        (lo, hi): (&[f64], &[f64]),
        hint: &[f64],
        stop: impl Fn() -> bool,
    ) -> Option<Incumbent> {
        let mut walk = prepare(p, ids, lo, hi, Some(hint), Some(&self), &stop)?;
        let cap = walk.budget.min(*self.visits);
        walk.budget = cap;
        let outcome = walk.repair(&[], &stop);
        *self.visits -= cap - walk.budget;
        outcome?;

        candidate(p, walk.x, ids, 0.)
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    (lo, hi): (&[f64], &[f64]),
    tolerance: f64,
    stop: impl Fn() -> bool,
    found: impl FnOnce(),
    reserve: impl FnOnce(Incumbent),
) -> Option<Incumbent> {
    if !fits(p) {
        // A clipped origin may already satisfy the rows. Check it
        // without building a transpose or allocating the walk.
        if stop() {
            return None;
        }

        let x = lo.iter().zip(hi).map(|(&l, &h)| 0f64.clamp(l, h)).collect();
        let point = candidate(p, x, ids, 0.)?;

        found();

        return Some(point);
    }
    let mut walk = start(p, ids, lo, hi, None, &stop)?;

    if p.objective().iter().all(|&c| c == 0.)
        && let Some(point) = choices::trial(&walk, ids, &stop)
    {
        found();
        return Some(point);
    }

    let repaired = walk.repair(&[], &stop).and_then(|()| {
        let (objective, violation) = super::assess_point(p, p.row_bounds(), &mut walk.x, ids, 0.)?;
        Some(Incumbent {
            x: walk.x.clone(),
            objective,
            violation,
        })
    });
    let restart = repaired.is_none();
    let Some(mut seed) = repaired.or_else(|| propagate::trial(&walk, ids, tolerance, &stop)) else {
        // Try one continuation if the cold walk ran out of work and
        // propagation failed. A mixed point can need a small continuous
        // adjustment even when its cached row activities appear feasible.
        if stop() || ids.len() == walk.x.len() {
            return None;
        }
        if !walk.bad.is_empty() {
            if walk.budget != 0 {
                return None;
            }
            walk.budget = 2 * p.constraints().nnz();
            walk.repair(&[], &stop)?;
        }
        if !stop()
            && let Some(point) = super::repair::continuous_rounded(
                p,
                ids,
                walk.x,
                tolerance.min(1e-10),
                &walk.integer,
            )
        {
            reserve(point);
        }
        return None;
    };
    found();

    if stop() {
        return Some(seed);
    }

    let tolerance = if restart { tolerance.min(1e-9) } else { 0. };

    if restart {
        // Keep the column index and penalties learned during repair.
        // Recompute activities because the dive changed the assignment.
        walk.x.copy_from_slice(&seed.x);
        walk.tabu.fill(0);
        walk.bad.clear();
        walk.position.fill(u32::MAX);

        for i in 0..walk.rows.len() {
            walk.rows[i].activity = p.constraints().row_dot(i, &walk.x);
            walk.refresh(i);
        }
    }

    let mut order = Vec::new();
    walk.improve(&mut order, &stop);

    walk.keep(&mut seed, ids, tolerance);

    // Early exchanges can consume slack that is much more valuable
    // elsewhere. Revisit the columns in deterministic shuffled orders.
    let mut state = 71u32;

    let mut repaired = false;
    const PASSES: usize = 4;
    for pass in 0..3 * PASSES {
        if stop() {
            break;
        }

        // After the integer exchanges, try replacing a continuous
        // shortfall or excess with the assignments in its only row.
        if pass == 2 * PASSES {
            order.retain(|&j| {
                !walk.integer[j as usize] && walk.columns.row(j as usize).0.len() == 1
            });

            if order.is_empty() {
                break;
            }
        }
        if pass != 0 {
            for k in (1..order.len()).rev() {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                order.swap(k, state as usize % (k + 1));
            }
        }
        let kind = match pass / PASSES {
            0 => Exchange::Single,
            1 => Exchange::Pair,
            _ => Exchange::Penalty,
        };

        let changed = walk.polish(&order, kind, &stop);

        if kind == Exchange::Penalty {
            repaired |= changed;

            if !repaired {
                break;
            }
        }

        if changed {
            walk.keep(&mut seed, ids, tolerance);
        }
    }

    if repaired && !stop() {
        walk.improve(&mut order, &stop);
        walk.polish(&order, Exchange::Single, &stop);

        if let Some(point) = candidate(p, walk.x, ids, tolerance)
            && p.sense().sign() * (point.objective - seed.objective) < 0.
        {
            return Some(point);
        }
    }

    Some(seed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    fn polished(p: &Problem, ids: &[usize]) -> Incumbent {
        let b = p.var_bounds();
        trial(
            p,
            ids,
            (b.lower(), b.upper()),
            0.,
            || false,
            || {},
            |_| panic!(),
        )
        .unwrap()
    }

    #[test]
    fn first_repair_preserves_a_feasible_start_without_polishing() {
        let p = Problem::maximize(
            vec![1., 2.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY], vec![1.]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let seed = feasible(&p, &[0, 1], b.lower(), b.upper(), None, || false).unwrap();
        assert_eq!(seed.objective, 0.);
        let better = polished(&p, &[0, 1]);
        assert_eq!(better.objective, 2.);
        assert!(feasible(&p, &[0, 1], b.lower(), b.upper(), None, || true).is_none());
    }

    #[test]
    fn repair_sparse_rows_and_columns_above_the_old_cutoffs() {
        for (m, n) in [(1, 100_001), (100_001, 1)] {
            let mut rhs = vec![0.; m];
            rhs[m - 1] = 1.;
            let p = Problem::minimize(
                vec![1.; n],
                Csr::from_triplets(m, n, [(m - 1, n - 1, 2.)]).unwrap(),
                Bounds::at_least(rhs).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();
            let b = p.var_bounds();
            let seed = feasible(&p, &[n - 1], b.lower(), b.upper(), None, || false).unwrap();
            assert_eq!(seed.x[n - 1], 1.);
            assert_eq!(seed.objective, 1.);
            assert_eq!(seed.violation, 0.);
        }
    }

    #[test]
    fn polish_reuses_storage_and_rechecks_after_moves() {
        let p = Problem::maximize(
            vec![1., 2.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1.]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1];
        let mut walk = start(&p, &ids, &[0.; 2], &[1.; 2], None, &|| false).unwrap();
        let mut seed = candidate(&p, vec![0.; 2], &ids, 0.).unwrap();
        let ptr = seed.x.as_ptr();

        walk.change(0, 1.);
        walk.keep(&mut seed, &ids, 0.);
        assert_eq!(seed.objective, 1.);
        walk.change(1, 1.);
        // Even a corrupted activity cache cannot admit the higher cost.
        walk.rows[0].activity = 1.;
        walk.keep(&mut seed, &ids, 0.);
        assert_eq!(seed.x, [1., 0.]);
        walk.change(0, 0.);
        walk.keep(&mut seed, &ids, 0.);
        assert_eq!(seed.objective, 2.);
        assert_eq!(seed.x, [0., 1.]);
        assert_eq!(ptr, seed.x.as_ptr());
    }

    #[test]
    fn root_retry_repairs_rounding_and_preserves_continuous_values() {
        // Rounding x up violates the row. Reduce y, leaving z untouched.
        let p = Problem::minimize(
            vec![-1., 0., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.25]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let retry =
            |x, stop| feasible(&p, &[0], &[0.; 3], &[1.; 3], Some(&[x, 0.5, 0.75]), || stop);
        assert!(retry(0.75, true).is_none());
        assert!(retry(f64::NAN, false).is_none());
        let point = retry(0.75, false).unwrap();
        assert_eq!(point.x, [1., 0.25, 0.75]);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn exchange_a_continuous_shortfall_for_two_binary_assignments() {
        let p = Problem::minimize(
            vec![2., 3., 10.],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![2.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let point = polished(&p, &[0, 1]);
        assert_eq!(point.x, [1., 1., 0.]);
        assert_eq!(point.objective, 5.);
    }

    #[test]
    fn repair_displaces_two_assignments_instead_of_transferring_the_penalty() {
        // Start with y and w assigned. Filling the first shortfall
        // requires x, displacing y. Move y to z and w to v.
        let lo = [0.; 7];
        let hi = [1.; 7];
        let p = Problem::minimize(
            vec![1., 1., 2., 1., 2., 10., 10.],
            Csr::from_triplets(
                5,
                7,
                [
                    (0, 0, 1.),
                    (0, 5, 1.),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (1, 6, 1.),
                    (2, 3, 1.),
                    (2, 4, 1.),
                    (3, 0, 1.),
                    (3, 1, 1.),
                    (4, 2, 1.),
                    (4, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., 1., 1., 0., 0.], vec![1.; 5]).unwrap(),
            Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3, 4];
        let seed = [0., 1., 0., 1., 0., 1., 0.];
        let mut walk = start(&p, &ids, &lo, &hi, Some(&seed), &|| false).unwrap();
        assert!(walk.exchange(&[5], &|| false));
        let point = candidate(&p, walk.x, &ids, 0.).unwrap();
        assert_eq!(point.x, [1., 0., 1., 0., 1., 0., 0.]);
        assert_eq!(point.objective, 5.);
    }

    #[test]
    fn two_switches_can_pay_for_one_shared_setup() {
        let p = Problem::maximize(
            vec![4., 4., -6.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 2, -1.)]).unwrap(),
            Bounds::at_most(vec![0.; 2]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let point = polished(&p, &[0, 1, 2]);
        assert_eq!(point.x, [1.; 3]);
        assert_eq!(point.objective, 2.);
    }

    #[test]
    fn exchanges_skip_an_unbounded_improving_side() {
        // Column 3 can grow without limit. Moving it to its infinite endpoint
        // must not stop the shared setup exchange of the other columns.
        let p = Problem::maximize(
            vec![4., 4., -6., 10.],
            Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 2, -1.)]).unwrap(),
            Bounds::at_most(vec![0.; 2]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1., 1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let point = polished(&p, &[0, 1, 2, 3]);
        assert_eq!(point.x[..3], [1.; 3]);
        assert_eq!(point.objective, 2.);
    }

    #[test]
    fn signed_jumps_repair_integer_and_continuous_rows() {
        // -2x >= 7 forces an integer jump past -3.5, then y fills
        // the equality. Moving z uses the last half unit of slack.
        let p = Problem::maximize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                3,
                3,
                [(0, 0, -2.), (1, 0, 1.), (1, 1, 1.), (2, 1, 1.), (2, 2, 1.)],
            )
            .unwrap(),
            Bounds::new(
                vec![7., 0.5, f64::NEG_INFINITY],
                vec![f64::INFINITY, 0.5, 5.],
            )
            .unwrap(),
            Bounds::new(vec![-10., 0., 0.], vec![0., 10., 10.]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let run = |stop: fn() -> bool| {
            trial(
                &p,
                &[0],
                (b.lower(), b.upper()),
                0.,
                stop,
                || {},
                |_| panic!(),
            )
        };
        assert!(run(|| true).is_none());
        let point = run(|| false).unwrap();
        assert_eq!(point.x, [-4., 4.5, 0.5]);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn profitable_exchanges_keep_their_repairs_and_reject_costly_ones() {
        // Neither x nor y can increase alone. Turning x on is worth
        // paying for z. Paying for w to turn y on would lose money.
        let p = Problem::maximize(
            vec![5., 4., -2., -6.],
            Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 3, -1.)]).unwrap(),
            Bounds::at_most(vec![0.; 2]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let point = polished(&p, &[0, 1, 2, 3]);
        assert_eq!(point.x, [1., 0., 1., 0.]);
        assert_eq!(point.objective, 3.);
    }

    #[test]
    fn later_exchange_can_reuse_a_shared_charge() {
        // x alone earns 10 and costs 7+5, so its first exchange fails.
        // Once y pays for z, adding x only needs the last switch.
        let p = Problem::maximize(
            vec![10., 8., -7., -5.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 2, -1.),
                    (1, 0, 1.),
                    (1, 3, -1.),
                    (2, 1, 1.),
                    (2, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![0.; 3]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let point = polished(&p, &[0, 1, 2, 3]);
        assert_eq!(point.x, [1.; 4]);
        assert_eq!(point.objective, 6.);
    }

    #[test]
    fn polish_a_propagated_seed_without_losing_it_on_cancellation() {
        // The small residual fails the initial exact check. Propagation
        // selects the first switch. Exchanging it requires flipping both.
        let p = Problem::minimize(
            vec![1., 0., 0.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::new(vec![1., 1e-12], vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let run = |cancel| {
            let found = std::cell::Cell::new(false);
            let point = trial(
                &p,
                &[0, 1],
                (&[0.; 3], &[1.; 3]),
                1e-9,
                || cancel && found.get(),
                || found.set(true),
                |_| panic!(),
            )
            .unwrap();
            assert!(found.get());
            assert!(point.violation <= 1e-9);

            point.x
        };
        assert_eq!(run(true), [1., 0., 0.]);
        assert_eq!(run(false), [0., 1., 0.]);
    }

    #[test]
    fn recheck_small_residuals_without_starting_a_dive_from_them() {
        // The unbounded column prevents propagation. Only the continuous
        // variable can absorb the small residual after exact repair fails.
        for (row, tolerance, valid) in [(1, 1e-8, true), (1, 1e-14, false), (0, 1e-8, false)] {
            let p = Problem::minimize(
                vec![1., 1.],
                Csr::from_triplets(1, 2, [(0, row, 1.)]).unwrap(),
                Bounds::equal_to(vec![1e-12]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1., f64::INFINITY]).unwrap(),
            )
            .unwrap();
            let b = p.var_bounds();
            let mut spare = None;
            let immediate = trial(
                &p,
                &[0],
                (b.lower(), b.upper()),
                tolerance,
                || false,
                || panic!(),
                |point| spare = Some(point),
            );
            assert!(immediate.is_none());
            assert_eq!(spare.is_some(), valid);

            if let Some(point) = spare {
                assert_eq!(point.x, [0., 1e-12]);
                assert_eq!(point.violation, 0.);
            }
        }
    }

    #[test]
    fn tiny_residual_in_cached_activity_is_not_a_feasible_point() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1e-12]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        assert!(trial(&p, &[0], (&[0.], &[1.]), 0., || false, || {}, |_| panic!()).is_none());
    }
}
