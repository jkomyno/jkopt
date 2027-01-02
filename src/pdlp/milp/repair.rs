//! Sparse local search for a first integer point when no basis is available.
//! Only checked points leave the search. Scores never enter the proof.

mod lift;

pub(super) use lift::{balance, repair as projected};

use super::{Incumbent, Problem, candidate, certificate::row_residual};

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let a = p.constraints();

    if ids.len() != n
        || !(2..=512).contains(&n)
        || a.nnz() > 50_000
        || p.num_rows() > 4096
        || stop()
    {
        return None;
    }
    let mut x = Vec::with_capacity(n);

    for (&l, &h) in lo.iter().zip(hi) {
        if l.ceil() > h.floor() {
            return None;
        }
        x.push(0f64.clamp(l.ceil(), h.floor()));
    }

    let cols = a.transpose();
    let b = p.row_bounds();
    let violation = |i: usize, v: f64| (v - b.upper()[i]).max(b.lower()[i] - v).max(0.);

    let mut activity = vec![0.; p.num_rows()];
    let mut penalty: Vec<_> = (0..p.num_rows())
        .map(|i| 1. / a.row(i).1.iter().fold(1f64, |m, v| m.max(v.abs())))
        .collect();

    let mut tabu = vec![0; n];
    let mut best = None;
    let steps = 2048.min(4_000_000 / (a.nnz() + n + p.num_rows()));

    for step in 0..steps {
        if stop() {
            break;
        }

        a.mul_vec(&x, &mut activity);

        let mut feasible = true;

        for (i, &v) in activity.iter().enumerate() {
            if violation(i, v) > 0. {
                penalty[i] *= 1.05;
                feasible = false;
            }
        }
        if feasible {
            let Some(point) = candidate(p, x.clone(), ids, 0.) else {
                break;
            };
            best = Some(point);
        }

        let mut chosen = None;
        let mut score = (f64::INFINITY, f64::INFINITY);

        for (j, &v) in x.iter().enumerate() {
            let (rows, weights) = cols.row(j);

            for d in [-1., 1.] {
                if v + d < lo[j] || v + d > hi[j] || (v + d).abs() > (1u64 << 53) as f64 {
                    continue;
                }
                let cost = p.sense().sign() * p.objective()[j] * d;

                if feasible && cost >= 0. {
                    continue;
                }

                let mut change = 0.;

                for (&i, &w) in rows.iter().zip(weights) {
                    let i = i as usize;
                    let r = activity[i];
                    change += penalty[i] * (violation(i, r + d * w) - violation(i, r));
                }
                if feasible && change > 0. {
                    continue;
                }
                if !feasible && tabu[j] > step && change >= 0. {
                    continue;
                }

                if (change, cost) < score {
                    score = (change, cost);
                    chosen = Some((j, d));
                }
            }
        }
        let Some((j, d)) = chosen else {
            break;
        };
        x[j] += d;
        tabu[j] = step + 5;
    }
    best
}

// A scaled LP can return the nearest float to a tight continuous
// endpoint on the wrong side. Move toward feasibility in original
// units. Only a full candidate check can accept the adjusted point.
pub(super) fn continuous(
    p: &Problem,
    ids: &[usize],
    mut x: Vec<f64>,
    tolerance: f64,
) -> Option<Incumbent> {
    let mut integer = vec![false; p.num_vars()];

    for &j in ids {
        integer[j] = true;
        x[j] = x[j].round();
    }

    continuous_rounded(p, ids, x, tolerance, &integer)
}

// Reuse the walk's integer mask when its assignment is already rounded.
pub(super) fn continuous_rounded(
    p: &Problem,
    ids: &[usize],
    mut x: Vec<f64>,
    tolerance: f64,
    integer: &[bool],
) -> Option<Incumbent> {
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        let residual = row_residual(p, rows, i, &x);

        if residual == 0. {
            continue;
        }

        let (cols, values) = p.constraints().row(i);
        let (&j, &a) = cols
            .iter()
            .zip(values)
            .filter(|&(&j, &a)| {
                let j = j as usize;
                !integer[j]
                    && a != 0.
                    && if (a > 0.) == (residual > 0.) {
                        x[j] > vars.lower()[j]
                    } else {
                        x[j] < vars.upper()[j]
                    }
            })
            .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))?;

        let j = j as usize;
        let delta = -residual / a;

        if !delta.is_finite() || delta.abs() > tolerance * x[j].abs().max(1.) {
            return None;
        }
        x[j] += delta;

        if row_residual(p, rows, i, &x) * residual.signum() > 0. {
            x[j] = if delta.is_sign_positive() {
                x[j].next_up()
            } else {
                x[j].next_down()
            };
        }
        x[j] = x[j].clamp(vars.lower()[j], vars.upper()[j]);
    }

    candidate(p, x, ids, tolerance)
}

pub(super) struct ChoiceRows {
    pub(super) groups: Vec<Vec<usize>>,
    pub(super) owner: Vec<Option<usize>>,
}

// Both LP rounding and pooled pricing require disjoint unit equalities
// with all remaining rows upper bounded and at least one switch column.
pub(super) fn disjoint(p: &Problem) -> Option<ChoiceRows> {
    let mut groups = Vec::new();

    let mut owner = vec![None; p.num_vars()];
    let b = p.row_bounds();

    for i in 0..p.num_rows() {
        if b.lower()[i] == 1. && b.upper()[i] == 1. {
            let (cols, values) = p.constraints().row(i);

            if cols.is_empty()
                || values.iter().any(|&v| v != 1.)
                || cols
                    .iter()
                    .any(|&j| owner[j as usize].replace(groups.len()).is_some())
            {
                return None;
            }

            groups.push(cols.iter().map(|&j| j as usize).collect());
        } else if b.lower()[i].is_finite() || b.upper()[i] < 0. {
            return None;
        }
    }

    (!groups.is_empty() && owner.contains(&None)).then_some(ChoiceRows { groups, owner })
}

// Round disjoint choice rows under packing constraints. Start with all
// capacities available and close unused switches before checking the point.
// Only the independent candidate check can change the incumbent.
pub(super) fn choices(
    p: &Problem,
    ids: &[usize],
    lp: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let a = p.constraints();
    let b = p.row_bounds();

    if n > 2048 || p.num_rows() > 512 || a.nnz() > 16384 || !super::binary(p, ids) || stop() {
        return None;
    }

    let ChoiceRows { mut groups, owner } = disjoint(p)?;

    for options in &mut groups {
        options.sort_by(|&j, &k| {
            lp[k]
                .total_cmp(&lp[j])
                .then_with(|| cost(p, j).total_cmp(&cost(p, k)))
        });
    }

    let columns = a.transpose();
    let mut gates = Vec::new();
    let mut capacity = b.upper().to_vec();

    for (j, chosen) in owner.iter().enumerate() {
        let (rows, vals) = columns.row(j);

        if chosen.is_some() {
            if vals.iter().any(|&v| v < 0.) {
                return None;
            }
        } else if let ([i], [v]) = (rows, vals)
            && *v < 0.
            && cost(p, j) >= 0.
        {
            capacity[*i as usize] -= v;
            gates.push((j, *i as usize, *v));
        } else {
            return None;
        }
    }

    let mut best: Option<Incumbent> = None;
    // Process required groups first. A singleton column in a choice
    // row gives the group a private fallback that uses no capacity.
    let optional = |g: &Vec<usize>| g.iter().any(|&j| columns.row(j).0.len() == 1);
    groups.sort_by(|a, b| {
        optional(a)
            .cmp(&optional(b))
            .then_with(|| lp[b[0]].total_cmp(&lp[a[0]]))
    });
    let required = groups.partition_point(|g| !optional(g));
    let update = |slack: &mut [f64], j: usize, sign: f64| {
        let (rows, vals) = columns.row(j);

        for (&i, &v) in rows.iter().zip(vals) {
            slack[i as usize] += sign * v;
        }
    };

    let fits = |slack: &[f64], j: usize| {
        let (rows, vals) = columns.row(j);
        rows.iter().zip(vals).all(|(&i, &v)| slack[i as usize] >= v)
    };

    for pass in 0..groups.len().min(32) {
        if stop() {
            break;
        }

        let mut slack = capacity.clone();

        let mut x = vec![0.; n];
        let mut complete = true;

        for group in &groups {
            let Some(&j) = group.iter().find(|&&j| fits(&slack, j)) else {
                complete = false;
                break;
            };
            x[j] = 1.;
            update(&mut slack, j, -1.);
        }

        if complete {
            // Free one choice at a time and reinsert its cheapest feasible
            // alternative, including a job initially skipped by rounding.
            for group in &groups {
                let old = *group.iter().find(|&&j| x[j] == 1.)?;
                update(&mut slack, old, 1.);
                let new = group
                    .iter()
                    .copied()
                    .filter(|&j| fits(&slack, j))
                    .min_by(|&j, &k| cost(p, j).total_cmp(&cost(p, k)))
                    .unwrap_or(old);
                update(&mut slack, new, -1.);
                x[old] = 0.;
                x[new] = 1.;
            }

            for &(j, i, v) in &gates {
                if slack[i] + v >= 0. {
                    slack[i] += v;
                } else {
                    x[j] = 1.;
                }
            }

            if let Some(point) = candidate(p, x, ids, 0.)
                && best
                    .as_ref()
                    .is_none_or(|old| p.sense().sign() * (point.objective - old.objective) < 0.)
            {
                best = Some(point);
            }
        }

        // Change which group wins ties for scarce capacity.
        let index = groups.len() - 1 - pass;
        groups.swap(if index < required { 0 } else { required }, index);
    }

    best
}

const FLIP_BITS: usize = 8;

fn flip_budget(p: &Problem) -> usize {
    let work = p.constraints().nnz() + p.num_vars() + p.num_rows();
    (200_000 / work.max(1)).min(1 << FLIP_BITS)
}

fn fractional(ids: &[usize], x: &[f64]) -> impl Iterator<Item = usize> {
    ids.iter()
        .copied()
        .filter(|&j| (x[j] - x[j].round()).abs() > 1e-6)
}

// The nearest integer in every column can violate a tight row. Try
// all adjacent roundings of a small fractional root in the original box.
pub(super) fn roundings(
    p: &Problem,
    ids: &[usize],
    root: &[f64],
    mut cutoff: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let choices = fractional(ids, root)
        .take(FLIP_BITS + 1)
        .collect::<Vec<_>>();

    let trials = 1 << choices.len();
    let batches = flip_budget(p) / trials;

    if batches == 0 {
        return None;
    }

    let vars = p.var_bounds();
    let shifts = ids
        .iter()
        .copied()
        .filter(|j| !choices.contains(j))
        .flat_map(|j| {
            let v = root[j].round();
            [(j, v - 1.), (j, v + 1.)]
        })
        .filter(|&(j, v)| v >= vars.lower()[j] && v <= vars.upper()[j]);

    let mut x = root.iter().map(|v| v.round()).collect::<Vec<_>>();
    let sign = p.sense().sign();
    let mut best = None;

    // If neither rounding can meet a demand, a supplier unused by
    // the LP may need one unit. Stop once a checked point is available.
    for shift in std::iter::once(None).chain(shifts.map(Some)).take(batches) {
        if let Some((j, v)) = shift {
            x[j] = v;
        }

        for mask in 0..trials {
            if stop() {
                return best;
            }

            for (i, &j) in choices.iter().enumerate() {
                x[j] = if mask & (1 << i) == 0 {
                    root[j].floor()
                } else {
                    root[j].ceil()
                };
            }

            if sign * p.objective_value(&x) < cutoff
                && let Some(point) = candidate(p, x.clone(), ids, 0.)
                && sign * point.objective < cutoff
            {
                cutoff = sign * point.objective;
                best = Some(point);
            }
        }

        if cutoff.is_finite() {
            break;
        }

        if let Some((j, _)) = shift {
            x[j] = root[j].round();
        }
    }

    best
}

// Fixing the bits leaves independent intervals if each row contains at
// most one continuous variable. Search the least expensive bits to change
// at the LP prices. Only a full candidate check can improve the incumbent.
pub(super) fn neighbors(
    p: &Problem,
    ids: &[usize],
    lp: &crate::Solution,
    mut cutoff: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let a = p.constraints();
    let b = p.row_bounds();
    let vars = p.var_bounds();
    let width = ids.len().min(FLIP_BITS);
    let trials = 1 << width;

    if trials > flip_budget(p)
        || lp.y.len() < p.num_rows()
        || !super::neighborhood::mixed_binary(p, ids)
        || stop()
    {
        return None;
    }

    // With a feasible point in hand, leave the work to branching when
    // the flip set cannot even fit all the fractional columns.
    if cutoff.is_finite() && fractional(ids, &lp.x).nth(width).is_some() {
        return None;
    }

    let mut continuous = vec![true; n];
    let mut start = vars.lower().to_vec();
    let mut reduced: Vec<_> = (0..n).map(|j| cost(p, j)).collect();

    for (j, &c) in reduced.iter().enumerate() {
        if c < 0. {
            start[j] = vars.upper()[j];
        }
    }

    for &j in ids {
        continuous[j] = false;
        start[j] = lp.x[j].round();
    }

    let mut sides = Vec::new();

    for (i, &price) in lp.y.iter().take(p.num_rows()).enumerate() {
        let (cols, vals) = a.row(i);
        let mut free = None;

        for (&j, &v) in cols.iter().zip(vals) {
            let j = j as usize;

            if continuous[j] && free.replace((j, v)).is_some() {
                return None;
            }
            reduced[j] -= price * v;
        }

        if let Some((j, v)) = free {
            let lower = cost(p, j) >= 0.;
            let side = if lower == (v > 0.) {
                b.lower()[i]
            } else {
                b.upper()[i]
            };
            sides.push((i, j, v, lower, side));
        }
    }

    let mut order = ids.to_vec();
    order.sort_by(|&j, &k| reduced[j].abs().total_cmp(&reduced[k].abs()));
    let mut best = None;
    let sign = p.sense().sign();

    for mask in 0..trials {
        if mask % 16 == 0 && stop() {
            break;
        }

        let mut x = start.clone();

        for (k, &j) in order[..width].iter().enumerate() {
            if mask & (1 << k) != 0 {
                x[j] = 1. - x[j];
            }
        }

        for &(i, j, v, lower, side) in &sides {
            let old = std::mem::take(&mut x[j]);
            let bound = (side - a.row_dot(i, &x)) / v;
            x[j] = if lower {
                old.max(bound)
            } else {
                old.min(bound)
            };
        }

        if x.iter().all(|v| v.is_finite())
            && sign * p.objective_value(&x) < cutoff
            && let Some(point) = candidate(p, x, ids, 0.)
            && sign * point.objective < cutoff
        {
            cutoff = sign * point.objective;
            best = Some(point);
        }
    }

    best
}

// Intersect the permitted intervals for moving one coordinate at a time.
// Prefer changes that repair the most violated rows, then break ties
// by objective. Every move must preserve all its other incident rows.
// Reuse the completed LP's scratch space across the short sequence.
pub(super) fn coordinate(
    p: &Problem,
    ids: &[usize],
    x: &mut Vec<f64>,
    tolerance: f64,
    work: super::certificate::BoxPrices<'_>,
    attempts: usize,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();

    if x.len() != n || work.0.iter().any(|v| v.len() < n) || stop() {
        return None;
    }
    let [lo, hi, hits] = work.0;
    let mut previous = f64::INFINITY;

    for remaining in (1..=attempts).rev() {
        lo[..n].copy_from_slice(p.var_bounds().lower());
        hi[..n].copy_from_slice(p.var_bounds().upper());
        hits[..n].fill(0.);

        let rows = p.row_bounds();
        let a = p.constraints();
        let mut violations = 0.;

        for i in 0..a.nrows() {
            if i % 256 == 0 && stop() {
                return None;
            }
            let y = a.row_dot(i, x);
            let l = rows.lower()[i] - y;
            let h = rows.upper()[i] - y;
            let failed = l > tolerance || h < -tolerance;
            let (cols, vs) = a.row(i);
            let mut possible = false;

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if v == 0. || (remaining == 1 && hits[j] != violations) {
                    continue;
                }
                if failed {
                    hits[j] += 1.;
                }

                let (left, right) = if v > 0. { (l, h) } else { (h, l) };
                lo[j] = lo[j].max(x[j] + left / v);
                hi[j] = hi[j].min(x[j] + right / v);
                possible |= lo[j] <= hi[j];
            }
            if failed {
                // Skip a walk that already needs a coordinated move.
                if !possible {
                    return None;
                }

                violations += 1.;
            }
        }

        if violations == 0. || violations >= previous {
            return None;
        }
        previous = violations;

        for &j in ids {
            lo[j] = lo[j].ceil();
            hi[j] = hi[j].floor();
        }

        let (j, value, _) = (0..n)
            .filter_map(|j| {
                if hits[j] == 0. || (remaining == 1 && hits[j] != violations) || lo[j] > hi[j] {
                    return None;
                }
                let price = cost(p, j);
                let value = if price > 0. && lo[j].is_finite() {
                    lo[j]
                } else if price < 0. && hi[j].is_finite() {
                    hi[j]
                } else {
                    x[j].clamp(lo[j], hi[j])
                };
                Some((j, value, price * (value - x[j])))
            })
            .min_by(|a, b| {
                hits[b.0]
                    .total_cmp(&hits[a.0])
                    .then_with(|| a.2.total_cmp(&b.2))
            })?;
        x[j] = value;

        if hits[j] == violations {
            return super::take_candidate(p, rows, x, ids, tolerance);
        }
    }
    None
}

fn cost(p: &Problem, j: usize) -> f64 {
    p.sense().sign() * p.objective()[j]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn one_coordinate_must_repair_every_violation_and_preserve_slack() {
        // Only y can fix both violations. The two sides require y >= 1
        // and y >= 1.5. A third row caps the correction.
        for (ids, cap, answer) in [
            (&[0][..], 2., Some(1.5)),
            (&[0, 1][..], 2., Some(2.)),
            (&[0, 1][..], 1.75, None),
        ] {
            let p = Problem::minimize(
                vec![0., 1., 0.],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, 2.),
                        (1, 1, -2.),
                        (1, 2, 1.),
                        (2, 0, 1.),
                        (2, 1, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![2., f64::NEG_INFINITY, 0.], vec![8., -3., cap]).unwrap(),
                Bounds::new(vec![0.; 3], vec![4.; 3]).unwrap(),
            )
            .unwrap();

            let mut x = vec![0.; 3];
            let work = super::super::certificate::BoxPrices([
                &mut [f64::NAN; 3],
                &mut [f64::NAN; 3],
                &mut [f64::NAN; 3],
            ]);
            let point = coordinate(&p, ids, &mut x, 0., work, 1, || false);
            assert_eq!(point.map(|v| v.x[1]), answer);
        }
    }

    #[test]
    fn successive_coordinates_can_fix_disjoint_violations() {
        // Increasing x or decreasing y alone leaves one row infeasible.
        // Tightening the third row makes the two repairs incompatible.
        for (limit, cap, expected) in [(1, 4., None), (2, 4., Some(vec![2., -1.5])), (4, 3., None)]
        {
            let p = Problem::maximize(
                vec![-1., 1.],
                Csr::from_triplets(3, 2, [(0, 0, 1.), (1, 1, -1.), (2, 0, 1.), (2, 1, -1.)])
                    .unwrap(),
                Bounds::new(vec![1.5, 1.5, f64::NEG_INFINITY], vec![4., 4., cap]).unwrap(),
                Bounds::new(vec![0., -3.], vec![3., 0.]).unwrap(),
            )
            .unwrap();

            let mut x = vec![0.; 2];
            let work = super::super::certificate::BoxPrices([
                &mut [f64::NAN; 2],
                &mut [f64::NAN; 2],
                &mut [f64::NAN; 2],
            ]);
            let point = coordinate(&p, &[0], &mut x, 0., work, limit, || false);
            assert_eq!(point.map(|v| v.x), expected);
        }
    }

    #[test]
    fn a_partial_flip_search_is_reserved_for_finding_a_first_point() {
        let p = Problem::minimize(
            [vec![0.; 9], vec![1.]].concat(),
            Csr::from_triplets(1, 10, (0..10).map(|j| (0, j, 1.))).unwrap(),
            Bounds::at_least(vec![4.5]).unwrap(),
            Bounds::new(vec![0.; 10], vec![1.; 10]).unwrap(),
        )
        .unwrap();

        let ids: Vec<_> = (0..9).collect();
        let mut lp = crate::Solver::new_simplex(&p, Settings::default())
            .unwrap()
            .solve();
        lp.x[..9].fill(0.5);
        lp.x[9] = 0.;
        let first = neighbors(&p, &ids, &lp, f64::INFINITY, || false).unwrap();
        assert_eq!(first.objective, 0.);
        assert!(neighbors(&p, &ids, &lp, 1., || false).is_none());

        lp.x[8] = 1.;
        let point = neighbors(&p, &ids, &lp, 1., || false).unwrap();
        assert_eq!(point.objective, 0.);
    }

    #[test]
    fn rounding_reserves_capacity_for_required_choices() {
        // One required job and one optional job share an activation.
        let p = Problem::minimize(
            vec![3., 1., 2., 10.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, -2.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 1, 1.),
                    (2, 2, 1.),
                    (2, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY, 1., 1.], vec![0., 1., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3];
        let lp = [0.6, 1., 0.2, 0.8];
        assert!(choices(&p, &ids, &lp, || true).is_none());
        let point = choices(&p, &ids, &lp, || false).unwrap();
        assert_eq!(point.x, [1., 1., 1., 0.]);
        assert_eq!(point.objective, 6.);
    }

    #[test]
    fn positive_cost_cutoff_bounds_a_cover_with_mixed_signs() {
        // 2x - y >= 3.5, 2y - x >= 3.5 has no finite upper bounds.
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, -1.), (1, 0, -1.), (1, 1, 2.)]).unwrap(),
            Bounds::at_least(vec![3.5; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_offset(-100.)
        .unwrap();

        let ids = [0, 1];
        let b = p.var_bounds();
        assert!(trial(&p, &ids, b.lower(), b.upper(), || true).is_none());
        let r = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, -88.);
    }

    #[test]
    fn aggregate_prices_bound_a_nonnegative_region_with_no_individual_caps() {
        // 2x-y <= 3, 2y-x <= 3 imply x+y <= 6.
        let p = Problem::maximize(
            vec![1.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, -1.), (1, 0, -1.), (1, 1, 2.)]).unwrap(),
            Bounds::at_most(vec![3.; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, 6.);
    }
}
