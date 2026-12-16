//! Reversible bound propagation for finding an incumbent. The approximate
//! intervals guide this dive only. They never restrict the search tree.

use super::{Incumbent, Problem, Walk, candidate};
use crate::Csr;

#[derive(Clone, Copy)]
struct Domain {
    lo: f64,
    hi: f64,
}

impl Domain {
    fn value(self) -> f64 {
        0f64.clamp(self.lo, self.hi)
    }
}

#[derive(Default, Clone, Copy)]
struct Row {
    min: f64,
    max: f64,
    value: f64,
    width: f64,
}

impl Row {
    fn can_tighten(&self, lo: f64, hi: f64) -> bool {
        self.max - lo < self.width || hi - self.min < self.width
    }

    fn update(&mut self, a: f64, old: Domain, new: Domain) {
        let l = a * (new.lo - old.lo);
        let u = a * (new.hi - old.hi);
        self.min += if a > 0. { l } else { u };
        self.max += if a > 0. { u } else { l };
        self.value += a * (new.value() - old.value());
    }
}

struct Dive<'a> {
    p: &'a Problem,
    columns: &'a Csr<f64>,
    integer: &'a [bool],
    vars: Vec<Domain>,
    rows: Vec<Row>,
    pending: Vec<u32>,
    queued: Vec<bool>,
    depth: u32,
    saved: Vec<u32>,
    trail: Vec<(u32, u32, Domain)>,
    budget: usize,
}

impl Dive<'_> {
    fn set(&mut self, j: usize, new: Domain, save: bool) {
        // A variable may tighten many times before the next split.
        // Save its initial interval just once at each open decision.
        if save && self.saved[j] != self.depth {
            self.trail.push((j as u32, self.saved[j], self.vars[j]));
            self.saved[j] = self.depth;
        }
        let old = std::mem::replace(&mut self.vars[j], new);
        let (rows, values) = self.columns.row(j);
        self.budget = self.budget.saturating_sub(rows.len());

        let b = self.p.row_bounds();

        for (&index, &a) in rows.iter().zip(values) {
            let i = index as usize;
            let row = &mut self.rows[i];
            row.update(a, old, new);

            // Only rollback widens a domain between row scans.
            if !save {
                row.width = row.width.max(a.abs() * (new.hi - new.lo));
            } else if !self.queued[i] && row.can_tighten(b.lower()[i], b.upper()[i]) {
                self.pending.push(index);
                self.queued[i] = true;
            }
        }
    }

    fn undo(&mut self, mark: usize) {
        for i in self.pending.drain(..) {
            self.queued[i as usize] = false;
        }
        while self.trail.len() > mark {
            let Some((j, level, old)) = self.trail.pop() else {
                break;
            };
            self.saved[j as usize] = level;
            self.set(j as usize, old, false);

            if self.budget == 0 {
                break;
            }
        }
    }

    fn propagate(&mut self, stop: &impl Fn() -> bool) -> bool {
        let b = self.p.row_bounds();

        while let Some(i) = self.pending.pop() {
            if self.budget == 0 || stop() {
                self.budget = 0;
                return false;
            }

            let i = i as usize;
            self.queued[i] = false;
            let row = self.rows[i];
            // Moving away from either maximizing or minimizing endpoint
            // can spend at most the corresponding row slack.
            let down = row.max - b.lower()[i];
            let up = b.upper()[i] - row.min;

            if down < -1e-8 || up < -1e-8 {
                return false;
            }

            // Every term can move by at most width. If both slacks
            // cover that movement, no endpoint can be excluded.
            if down >= row.width && up >= row.width {
                self.budget -= 1;
                continue;
            }

            let mut width = 0f64;
            let (cols, values) = self.p.constraints().row(i);
            self.budget = self.budget.saturating_sub(cols.len() + 1);

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                let v = self.vars[j];

                if v.lo == v.hi || a == 0. {
                    continue;
                }
                let (l, u) = if a > 0. { (down, up) } else { (up, down) };
                let mut lo = v.hi - l / a.abs();
                let mut hi = v.lo + u / a.abs();

                if self.integer[j] {
                    lo = (lo - 1e-8).ceil();
                    hi = (hi + 1e-8).floor();
                }
                lo = lo.max(v.lo);
                hi = hi.min(v.hi);

                if lo > hi {
                    if self.integer[j] || (lo - hi) * a.abs() > 1e-8 {
                        return false;
                    }
                    // The same continuous endpoint computed from opposite
                    // ends of the interval can round in opposite directions.
                    // Limit the discrepancy in row units. The final candidate
                    // must still pass the original feasibility check.
                    lo = lo.midpoint(hi).clamp(v.lo, v.hi);
                    hi = lo;
                }

                if lo > v.lo + 1e-9 || hi < v.hi - 1e-9 {
                    self.set(j, Domain { lo, hi }, true);
                }
                let v = self.vars[j];
                width = width.max(a.abs() * (v.hi - v.lo));
            }
            self.rows[i].width = width;
        }
        true
    }

    // Repair the first violated row in cyclic order. Rank its moves
    // by the change in violations measured in units of column movement.
    fn choice(
        &mut self,
        cursor: &mut usize,
        order: &[u32],
    ) -> Option<(usize, Domain, Option<Domain>)> {
        let b = self.p.row_bounds();

        for _ in 0..self.rows.len() {
            self.budget = self.budget.checked_sub(1)?;
            let i = order[*cursor] as usize;
            *cursor = (*cursor + 1) % order.len();
            let y = self.rows[i].value;
            let gap = y.clamp(b.lower()[i], b.upper()[i]) - y;

            if gap.abs() <= 1e-8 {
                continue;
            }

            let (cols, values) = self.p.constraints().row(i);
            self.budget = self.budget.saturating_sub(cols.len() + 1);
            let mut best = None;
            let mut score = f64::INFINITY;

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                let v = self.vars[j];
                let x = v.value();
                let d = gap / a;
                let step = if !self.integer[j] {
                    d
                } else if d > 0. {
                    d.ceil()
                } else {
                    d.floor()
                };

                let z = (x + step).clamp(v.lo, v.hi);

                if z == x || !z.is_finite() {
                    continue;
                }

                let (rows, coeff) = self.columns.row(j);
                self.budget = self.budget.saturating_sub(rows.len());
                let mut cost = 0.;

                for (&r, &w) in rows.iter().zip(coeff) {
                    let r = r as usize;
                    let old = self.rows[r].value;
                    let error = |y: f64| (y - y.clamp(b.lower()[r], b.upper()[r])).abs();
                    cost += (error(old + w * (z - x)) - error(old)) / w.abs();
                }

                if cost < score {
                    score = cost;
                    let (first, second) = if !self.integer[j] {
                        (Domain { lo: z, hi: z }, None)
                    } else if z > x {
                        (Domain { lo: z, ..v }, Some(Domain { hi: z - 1., ..v }))
                    } else {
                        (Domain { hi: z, ..v }, Some(Domain { lo: z + 1., ..v }))
                    };
                    best = Some((j, first, second));
                }
            }

            return best;
        }
        None
    }

    fn run(
        &mut self,
        order: &[u32],
        ids: &[usize],
        tolerance: f64,
        stop: &impl Fn() -> bool,
    ) -> Option<Incumbent> {
        let mut branches = Vec::new();
        let mut cursor = 0;
        let mut conflicts = 0;
        let mut deepest = 0;

        while self.budget > 0 && !stop() {
            if self.propagate(stop) {
                // Forget old alternatives before the log grows beyond a few
                // MiB. The current point and domains stay intact. This only
                // limits backtracking inside the heuristic.
                if self.trail.len() >= 65_536 {
                    branches.clear();
                    self.trail.clear();
                    self.depth = 0;
                    deepest = 0;
                    self.saved.fill(0);
                }

                // Save the complementary integer interval. Continuous
                // repairs are tentative and undone with the last split.
                if let Some((j, first, second)) = self.choice(&mut cursor, order) {
                    if let Some(other) = second {
                        branches.push((self.trail.len(), j, other));
                        self.depth += 1;
                    }
                    if self.depth > deepest {
                        deepest = self.depth;
                        conflicts = 0;
                    }
                    self.set(j, first, true);
                    continue;
                }
                if self.budget == 0 || stop() {
                    return None;
                }

                let x = self.vars.iter().map(|v| v.value()).collect();

                if let Some(point) = candidate(self.p, x, ids, tolerance.min(1e-9)) {
                    return Some(point);
                }
            }
            if self.budget == 0 {
                return None;
            }

            // Repeated dead ends at the same or shallower depth can
            // consume the whole dive. Leave time for the other row
            // order or the LP. This never prunes a search node.
            conflicts += 1;

            if conflicts >= 32 {
                return None;
            }

            let (mark, j, other) = branches.pop()?;
            self.depth -= 1;
            self.undo(mark);

            if self.budget == 0 || stop() {
                return None;
            }
            self.set(j, other, true);
        }
        None
    }
}

pub(super) fn trial(
    walk: &Walk<'_>,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let (p, lo, hi) = (walk.p, walk.lo, walk.hi);
    let a = p.constraints();
    let m = p.num_rows();

    if stop()
        || lo
            .iter()
            .zip(hi)
            .any(|(&l, &u)| !l.is_finite() || !u.is_finite() || l > u)
    {
        return None;
    }

    let mut order: Vec<_> = (0..m as u32).collect();
    let attempt = |order: &[u32], budget: usize| {
        let vars: Vec<_> = lo
            .iter()
            .zip(hi)
            .map(|(&lo, &hi)| Domain { lo, hi })
            .collect();

        let mut rows = vec![Row::default(); m];

        for (i, row) in rows.iter_mut().enumerate() {
            let (cols, values) = a.row(i);

            for (&j, &v) in cols.iter().zip(values) {
                let x = vars[j as usize];
                row.update(v, Domain { lo: 0., hi: 0. }, x);
                row.width = row.width.max(v.abs() * (x.hi - x.lo));
            }
        }

        let mut dive = Dive {
            p,
            integer: &walk.integer,
            vars,
            columns: &walk.columns,
            rows,
            pending: order.iter().rev().copied().collect(),
            queued: vec![true; m],
            trail: Vec::new(),
            saved: vec![0; p.num_vars()],
            depth: 0,
            budget,
        };

        dive.run(order, ids, tolerance, &stop)
    };

    let point = attempt(&order, 4_000_000);

    if point.is_some() || stop() {
        return point;
    }

    // Give short constraints priority and group similar column ranges
    // without moving matrix entries or rebuilding the column index.
    order.sort_by_cached_key(|&i| {
        let (cols, _) = a.row(i as usize);
        (
            cols.len() as u32,
            cols.first().copied().unwrap_or_default(),
            cols.last().copied().unwrap_or_default(),
        )
    });

    if stop() || order.is_sorted() {
        return None;
    }

    attempt(&order, 2_000_000)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn tolerate_cancellation_in_a_singleton_but_recheck_the_original_rows() {
        // For x = 0.3 in [0,1], the computed lower endpoint
        // 1 - (1 - 0.3) exceeds the upper endpoint 0.3.
        let solve = |cap| {
            let p = Problem::minimize(
                vec![0.; 2],
                Csr::from_triplets(3, 2, [(0, 0, 1.), (1, 0, 1.), (2, 1, 1.)]).unwrap(),
                Bounds::new(vec![0.3, 0., 1.], vec![0.3, cap, 1.]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
            )
            .unwrap();
            let b = p.var_bounds();
            let walk =
                super::super::start(&p, &[1], b.lower(), b.upper(), None, &|| false).unwrap();
            trial(&walk, &[1], 1e-9, || false)
        };

        let point = solve(1.).unwrap();
        assert!((point.x[0] - 0.3).abs() <= f64::EPSILON);
        assert_eq!(point.x[1], 1.);
        assert!(solve(0.3 - 5e-9).is_none());
    }

    #[test]
    fn propagate_a_shared_quota_within_the_dive_budget() {
        // Each pair needs one switch. The first switch in every pair
        // spends a shared quota. Rescanning that row after each choice
        // would cost over eight million visits before the quota binds.
        let n = 4096;
        let entries = (0..n).flat_map(|i| [(i, 2 * i, 1.), (i, 2 * i + 1, 1.), (n, 2 * i, -1.)]);

        let mut lo = vec![1.; n + 1];
        let mut hi = lo.clone();
        lo[n] = -2048.;
        hi[n] = 0.;
        let p = Problem::minimize(
            vec![0.; 2 * n],
            Csr::from_triplets(n + 1, 2 * n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 2 * n], vec![1.; 2 * n]).unwrap(),
        )
        .unwrap();

        let ids: Vec<_> = (0..2 * n).collect();
        let bounds = p.var_bounds();
        let walk =
            super::super::start(&p, &ids, bounds.lower(), bounds.upper(), None, &|| false).unwrap();
        let point = trial(&walk, &ids, 0., || false).unwrap();
        assert_eq!(point.x.iter().sum::<f64>(), n as f64);
        assert!(point.x.iter().step_by(2).sum::<f64>() <= 2048.);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn reconsider_a_continuous_fixing_in_a_different_row_order() {
        // Repairing x+y+d=1 first fixes continuous x to one. Then
        // x+z<=1 forces z=0 and y+z=1 forces y=1, a contradiction.
        // Starting with the short rows selects y first instead.
        let p = Problem::minimize(
            vec![0.; 5],
            Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 3, 1.),
                    (2, 1, 1.),
                    (2, 3, 1.),
                    (3, 1, 1.),
                    (3, 4, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., 0., 1., 0.], vec![1., 1., 1., 0.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap();

        let ids = [1, 2, 3, 4];
        let b = p.var_bounds();
        let walk = super::super::start(&p, &ids, b.lower(), b.upper(), None, &|| false).unwrap();
        let point = trial(&walk, &ids, 0., || false).unwrap();
        assert_eq!(point.x, [0., 1., 0., 0., 1.]);
    }

    #[test]
    fn backtrack_from_an_odd_cycle_and_recover_continuous_flow() {
        // Both switches repair the first row at equal cost. Selecting
        // x activates an odd cycle of binary equations u + v = 1.
        // The alternative y requires signed continuous flow f = -y/2.
        let mut entries = vec![(0, 0, 1.), (0, 1, 1.), (7, 1, 1.), (7, 5, 2.)];

        for i in 0..3 {
            for r in [1 + 2 * i, 2 + 2 * i] {
                entries.push((r, 2 + i, 1.));
                entries.push((r, 2 + (i + 1) % 3, 1.));
            }
            entries.push((1 + 2 * i, 0, -1.));
            entries.push((2 + 2 * i, 0, 1.));
        }

        let p = Problem::minimize(
            vec![0.; 6],
            Csr::from_triplets(8, 6, entries).unwrap(),
            Bounds::new(
                vec![1., 0., 0., 0., 0., 0., 0., 0.],
                vec![1., 2., 2., 2., 2., 2., 2., 0.],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 0., 0., 0., -1.], vec![1.; 6]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3, 4];
        let bounds = p.var_bounds();
        let make = || {
            super::super::start(&p, &ids, bounds.lower(), bounds.upper(), None, &|| false).unwrap()
        };
        assert!(trial(&make(), &ids, 0., || true).is_none());
        let point = trial(&make(), &ids, 0., || false).unwrap();
        assert_eq!(&point.x[..2], &[0., 1.]);
        assert_eq!(point.x[5], -0.5);
        assert_eq!(point.violation, 0.);
    }
}
