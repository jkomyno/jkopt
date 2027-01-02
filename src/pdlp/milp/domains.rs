//! Integer domain tightening and finite representatives for one-sided domains.

use super::{Bounds, Problem};

const EXACT: f64 = (1u64 << 53) as f64;

// Selecting every cheapest endpoint proves a global bound. If that
// corner passes the original model exactly, no relaxation is needed.
// Borrow the bound arrays for the trial and restore them on failure.
pub(super) fn cheapest(
    p: &Problem,
    ids: &[usize],
    lo: &mut Vec<f64>,
    hi: &mut [f64],
) -> Option<super::Incumbent> {
    let sign = p.sense().sign();

    for ((l, h), &c) in lo.iter_mut().zip(hi.iter_mut()).zip(p.objective()) {
        if *l < *h && (sign * c < 0. || (c == 0. && !l.is_finite())) {
            std::mem::swap(l, h);
        }
    }

    let rows = p.row_bounds();
    let mut point = super::take_candidate(p, rows, lo, ids, 0.);

    if point.is_none() && lo.iter().all(|v| v.is_finite()) {
        // A zero-price quantity can use either endpoint. Try
        // the other end when it is the only one left to move
        // in a violated row, then check every row again.
        let mut moved = false;

        for i in 0..p.num_rows() {
            let mut options = p
                .constraints()
                .row(i)
                .0
                .iter()
                .map(|&j| j as usize)
                .filter(|&j| p.objective()[j] == 0. && lo[j] < hi[j] && hi[j].is_finite());
            let Some(j) = options.next() else {
                continue;
            };

            if options.next().is_none()
                && super::row_distance(p, lo, i, rows.lower()[i], rows.upper()[i]) > 0.
            {
                std::mem::swap(&mut lo[j], &mut hi[j]);
                moved = true;
            }
        }
        if moved {
            point = super::take_candidate(p, rows, lo, ids, 0.);
        }
    }
    if point.is_none() {
        // All integer endpoints were integral on entry. Sorting
        // undoes both kinds of swaps without a separate trail.
        for (l, h) in lo.iter_mut().zip(hi) {
            if *l > *h {
                std::mem::swap(l, h);
            }
        }
    }

    point
}

// Check explicit bounds before tightening can hide a range error,
// and implied bounds before rounding them or deriving integer cuts.
pub(super) fn validate(ids: &[usize], lo: &[f64], hi: &[f64]) -> Result<(), super::MilpError> {
    for &j in ids {
        if [lo[j], hi[j]]
            .iter()
            .any(|v| v.is_finite() && v.abs() > EXACT)
        {
            return Err(super::MilpError::InvalidDomain(j));
        }
    }
    Ok(())
}

// Propagation rounds continuous intervals outward. Their integer hulls
// can still force a fixing or prove that this child has no completion.
pub(super) fn apply_implied(vars: &Bounds, ids: &[usize], lo: &mut [f64], hi: &mut [f64]) -> bool {
    lo.copy_from_slice(vars.lower());
    hi.copy_from_slice(vars.upper());

    super::presolve::integer_hull(ids, lo, hi).is_some()
}

// Orient each missing side as t -> +infinity. A smaller t must never
// worsen the objective. Keep all other variables fixed. Rows in which
// decreasing t could hurt must reduce to either:
//   * a covering row with a finite worst-case demand, or
//   * a difference t_i >= t_j + d with a finite upper bound on d.
//
// Choose a feasible representative minimizing sum(t) below the given
// point. If every t exceeds the demand ceiling H, decrease all by one.
// If a gap in sorted t exceeds D >= max d, decrease only the upper
// group by one (provided it stays >= H). Each move preserves differences
// crossing the gap. Thus k values fit below H + (k-1)D. These are search
// bounds only, never LP certificates on the unrestricted model.
pub(super) fn cap(
    p: &Problem,
    ids: &[usize],
    lo: &mut [f64],
    hi: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let mut direction = vec![0.; lo.len()];
    let mut base = f64::NEG_INFINITY;
    let mut count = 0usize;

    for &j in ids {
        let cost = p.sense().sign() * p.objective()[j];
        let (d, l) = if lo[j].is_finite() && hi[j].is_infinite() && cost >= 0. {
            (1., lo[j])
        } else if hi[j].is_finite() && lo[j].is_infinite() && cost <= 0. {
            (-1., -hi[j])
        } else {
            continue;
        };

        if direction[j] == 0. {
            count += 1;
        }
        direction[j] = d;
        base = base.max(l.ceil());
    }
    if count == 0 {
        return None;
    }

    let sums = totals(p, &direction, lo)?;

    let mut derived = vec![false; lo.len()];

    let mut defining = vec![false; p.num_rows()];

    for &(i, j) in &sums {
        derived[j] = true;
        defining[i] = true;
    }

    let mut step = 0f64;
    let b = p.row_bounds();

    for (i, &skip) in defining.iter().enumerate() {
        if skip {
            continue;
        }

        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, vs) = p.constraints().row(i);

        for (s, mut demand) in [(1., b.lower()[i]), (-1., -b.upper()[i])] {
            if !demand.is_finite() {
                continue;
            }

            let mut positive = 0;
            let mut negative = 0;
            let mut gain = 0.;
            let mut loss = 0.;
            let mut minimum = 0.;

            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;
                let v = a * s;
                let w = v * direction[j];
                let endpoint = if v > 0. { lo[j] } else { hi[j] };

                if w > 0. {
                    // The reduction of a derived total can be larger
                    // than a unit step. Only allow uses that benefit.
                    if derived[j] {
                        return None;
                    }

                    positive += 1;
                    gain = w;
                    minimum = (minimum + (v * endpoint).next_down()).next_down();
                } else if w < 0. {
                    negative += 1;
                    loss = -w;
                } else {
                    demand = (demand - (v * endpoint).next_down()).next_up();
                }
            }
            if positive == 0 {
                continue;
            }

            // A total may stay large even when each input is small.
            // Never use its change to justify lowering another variable.
            if cols.iter().any(|&j| derived[j as usize]) || !demand.is_finite() {
                return None;
            }
            if negative != 0 {
                if positive != 1 || negative != 1 || gain != loss {
                    return None;
                }
                step = step.max((demand / gain).next_up().ceil());
                continue;
            }

            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;
                let w = s * a * direction[j];

                if w > 0. {
                    let l = if direction[j] > 0. { lo[j] } else { -hi[j] };
                    let other = (minimum - (w * l).next_up()).next_down();
                    let cap = ((demand - other).next_up() / w).next_up().ceil();

                    if !cap.is_finite() {
                        return None;
                    }
                    base = base.max(cap);
                }
            }
        }
    }

    if base.abs() > EXACT || step > EXACT {
        return None;
    }
    let max = base as i128 + (count as i128 - 1) * step as i128;

    if max > EXACT as i128 {
        return None;
    }

    let mut limits = hi.to_vec();

    for &j in ids {
        if direction[j] > 0. && !derived[j] {
            limits[j] = max as f64;
        }
    }
    // Unresolved dependencies (including cycles) leave an infinite
    // right endpoint. Publish no partial caps in that case.
    for _ in 0..16 {
        let mut changed = false;

        for &(i, j) in &sums {
            if limits[j].is_finite() {
                continue;
            }

            let (cols, vs) = p.constraints().row(i);
            let mut limit = 0.;

            for (&k, &a) in cols.iter().zip(vs) {
                if k as usize != j {
                    limit = (limit + (a * limits[k as usize]).next_up()).next_up();
                }
            }
            if limit.is_finite() && limit <= EXACT {
                limits[j] = limit.ceil();
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    if sums.iter().any(|&(_, j)| !limits[j].is_finite()) {
        return None;
    }

    for &j in ids {
        if direction[j] > 0. {
            hi[j] = limits[j];
        }
        if direction[j] < 0. {
            lo[j] = -(max as f64);
        }
    }
    Some(())
}

// A nonnegative integer total z = sum a_j x_j can be recomputed
// when a contributor decreases. Integral weights keep z integral
// even with fixed continuous contributors. Never move an input up.
fn totals(p: &Problem, direction: &[f64], lo: &[f64]) -> Option<Vec<(usize, usize)>> {
    let mut sums = Vec::new();

    let mut defined = vec![false; lo.len()];

    for i in 0..p.num_rows() {
        if p.row_bounds().lower()[i] != 0. || p.row_bounds().upper()[i] != 0. {
            continue;
        }
        let (cols, vs) = p.constraints().row(i);
        let Some(k) = vs.iter().position(|&a| a < 0.) else {
            continue;
        };
        let j = cols[k] as usize;

        if vs[k] != -1. || direction[j] != 1. || p.var_bounds().lower()[j] != 0. || cols.len() < 3 {
            continue;
        }

        if cols.iter().zip(vs).all(|(&c, &a)| {
            let k = c as usize;
            j == k || (a > 0. && a.fract() == 0. && lo[k] >= 0. && direction[k] >= 0.)
        }) {
            if std::mem::replace(&mut defined[j], true) {
                return None;
            }
            sums.push((i, j));
        }
    }

    Some(sums)
}

// A nonnegative multiplier on finite upper rows gives q'x <= b.
// For x >= 0 and q > 0, each x_j <= b/q_j. Cyclic projections only
// suggest multipliers. Rebuild the sum with directed rounding.
pub(super) fn aggregate(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    if p.num_vars() > 512
        || p.num_rows() > 4096
        || p.constraints().nnz() > 50_000
        || lo.iter().any(|&l| l < 0.)
        || !ids.iter().any(|&j| hi[j].is_infinite())
    {
        return None;
    }
    let cols = p.constraints().transpose();
    let b = p.row_bounds().upper();
    let mut y = vec![0.; b.len()];

    for _ in 0..64 {
        if stop() {
            return None;
        }

        for j in 0..lo.len() {
            let (rows, vs) = cols.row(j);
            let mut dot = 0.;
            let mut norm = 0.;

            for (&i, &a) in rows.iter().zip(vs) {
                if b[i as usize].is_finite() {
                    dot += a * y[i as usize];
                    norm += a * a;
                }
            }
            if dot < 1. && norm > 0. {
                let t = (1. - dot) / norm;

                for (&i, &a) in rows.iter().zip(vs) {
                    let i = i as usize;

                    if b[i].is_finite() {
                        y[i] = (y[i] + t * a).max(0.);
                    }
                }
            }
        }

        let mut rhs = 0.;

        for (&v, &r) in y.iter().zip(b) {
            if v > 0. {
                rhs = (rhs + (v * r).next_up()).next_up();
            }
        }
        if !rhs.is_finite() || rhs < 0. {
            continue;
        }

        let mut limits = Vec::new();

        for (j, &lower) in lo.iter().enumerate() {
            let (rows, vs) = cols.row(j);
            let mut q = 0.;

            for (&i, &v) in rows.iter().zip(vs) {
                q = (q + (v * y[i as usize]).next_down()).next_down();
            }
            if !(q > 0. && q.is_finite()) {
                break;
            }
            let limit = (rhs / q).next_up();

            if !limit.is_finite() || limit < lower || limit > EXACT {
                break;
            }
            limits.push(limit);
        }
        if limits.len() == lo.len() {
            for &j in ids {
                hi[j] = hi[j].min(limits[j]);
            }
            return Some(());
        }
    }
    None
}

// A feasible incumbent in a nonnegative cost orthant bounds every
// improving solution. Check its activities outward before using it.
pub(super) fn cutoff(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &mut [f64],
    x: &[f64],
) -> Option<()> {
    let sign = p.sense().sign();

    if lo.iter().any(|&l| l < 0.) || p.objective().iter().any(|&c| sign * c < 0.) {
        return None;
    }
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        let (cols, vs) = p.constraints().row(i);
        let (mut l, mut h) = (0., 0.);

        for (&j, &v) in cols.iter().zip(vs) {
            let t = v * x[j as usize];

            if !t.is_finite() {
                return None;
            }
            l = (l + t.next_down()).next_down();
            h = (h + t.next_up()).next_up();
        }
        if !(l >= rows.lower()[i] && h <= rows.upper()[i]) {
            return None;
        }
    }

    let mut cost = 0.;

    for (&c, &v) in p.objective().iter().zip(x) {
        cost = (cost + (sign * c * v).next_up()).next_up();
    }
    for &j in ids {
        let price = sign * p.objective()[j];

        if price > 0. {
            hi[j] = hi[j].min((cost / price).next_up());
        }
    }
    Some(())
}

// On an equilibrated model, finite upper endpoints can keep roundoff
// on a continuous column from invalidating a dual bound. If all terms
// are nonnegative, each is at most the incumbent's total variable cost
// at any improving solution. Accumulate outwards, excluding the offset.
pub(super) fn bound_cost(p: &Problem, lo: &[f64], hi: &mut [f64], point: &super::Incumbent) {
    let sign = p.sense().sign();

    if point.violation != 0.
        || lo.iter().any(|&v| v < 0.)
        || p.objective().iter().any(|&v| sign * v < 0.)
    {
        return;
    }

    let mut total = 0.;

    for (&v, &cost) in point.x.iter().zip(p.objective()) {
        total = (sign * cost).mul_add(v, total).next_up();
    }

    for (j, h) in hi.iter_mut().enumerate() {
        let c = sign * p.objective()[j];

        if h.is_infinite() && c > 0. {
            *h = (total / c).next_up().max(lo[j]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::presolve;
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn corner_trial_swaps_free_endpoints_and_restores_a_failed_attempt() {
        for sign in [1., -1.] {
            for cap in [2., 3.] {
                let build = if sign > 0. {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = build(
                    vec![sign, -sign, 0.],
                    Csr::from_triplets(2, 3, [(0, 1, -1.), (0, 2, 1.), (1, 2, 1.)]).unwrap(),
                    Bounds::new(vec![0., f64::NEG_INFINITY], vec![f64::INFINITY, cap]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![2., 2., 3.]).unwrap(),
                )
                .unwrap();

                let mut lo = vec![0.; 3];
                let mut hi = [2., 2., 3.];
                let address = lo.as_ptr();
                let trial = cheapest(&p, &[0, 1], &mut lo, &mut hi);

                if cap == 3. {
                    let point = trial.unwrap();
                    assert_eq!(point.x, [0., 2., 3.]);
                    assert_eq!(point.objective, -2. * sign);
                    assert_eq!(point.x.as_ptr(), address);
                } else {
                    // The optimum is feasible at the interior quantity 2.
                    // Neither failed endpoint may change the next LP.
                    assert!(trial.is_none());
                    assert_eq!(lo, [0.; 3]);
                    assert_eq!(hi, [2., 2., 3.]);
                }
            }
        }
    }

    #[test]
    fn a_chain_of_integer_lots_reaches_all_cheapest_endpoints_without_an_lp() {
        // u >= 7/4, 3x >= 4u, v >= (5x + 2)/4, 6y >= 4v.
        for sign in [1., -1.] {
            let build = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            for cap in [5., 6.] {
                let p = build(
                    vec![2. * sign, sign, sign, 3. * sign],
                    Csr::from_triplets(
                        5,
                        4,
                        [
                            (0, 0, 1.),
                            (0, 1, 1.),
                            (1, 1, 6.),
                            (1, 3, -4.),
                            (2, 3, 4.),
                            (2, 0, -5.),
                            (3, 0, 3.),
                            (3, 2, -4.),
                            (4, 2, 4.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(
                        vec![f64::NEG_INFINITY, 0., 2., 0., 7.],
                        vec![
                            cap,
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 4], vec![10., 10., f64::INFINITY, f64::INFINITY]).unwrap(),
                )
                .unwrap();
                let answer = solve_milp(&p, &[1, 0], Settings::default(), 1).unwrap();
                assert_eq!((answer.nodes, answer.iterations), (0, 0));

                if cap == 5. {
                    assert_eq!(answer.status, MilpStatus::Infeasible);
                    assert!(answer.incumbent.is_none());
                } else {
                    assert_eq!(answer.status, MilpStatus::Optimal);
                    let point = answer.incumbent.unwrap();
                    assert_eq!(point.x, [3., 3., 1.75, 4.25]);
                    assert_eq!(point.objective, 23.5 * sign);
                    assert_eq!(answer.best_bound, Some(point.objective));
                    assert_eq!(point.violation, 0.);
                }
            }
        }
    }

    #[test]
    fn a_retry_can_fix_a_negative_integer_without_rounding_a_continuous_column() {
        // 2x + y = -3, with y fixed by the branch. At y=1, x=-2.
        // At y=0 the LP is feasible but there is no integer x.
        for y in [0., 1., 0.5] {
            let p = Problem::minimize(
                vec![1., 0., 1.],
                Csr::from_triplets(2, 3, [(0, 0, 2.), (0, 1, 1.), (1, 2, 4.)]).unwrap(),
                Bounds::equal_to(vec![-3., 1.]).unwrap(),
                Bounds::new(vec![-4., y, 0.], vec![0., y, 1.]).unwrap(),
            )
            .unwrap();

            let presolve::Reduction::Tightened(vars) = presolve::propagate(&p, None, || false)
            else {
                panic!("expected row implications");
            };

            let (mut lo, mut hi) = ([0.; 3], [0.; 3]);
            let valid = apply_implied(&vars, &[0], &mut lo, &mut hi);
            assert_eq!(valid, y == 1.);

            if valid {
                assert_eq!((lo[0], hi[0]), (-2., -2.));
                assert!(lo[2] <= 0.25 && hi[2] >= 0.25 && hi[2] < 0.26);
            }

            assert_eq!(p.var_bounds().lower()[0], -4.);
        }
    }

    #[test]
    fn totals_follow_reduced_inputs_but_cannot_justify_another_reduction() {
        // z = 2x+y, x >= 4. Publishing a common cap for x and z
        // would incorrectly exclude the optimum z = 8.
        for dependent in [false, true] {
            let mut rows = vec![(0, 0, 2.), (0, 1, 1.), (0, 2, -1.), (1, 0, 1.)];

            if dependent {
                rows.push((2, 0, 1.));
                rows.push((2, 2, -1.));
            }

            let p = Problem::minimize(
                vec![0., 0., 1.],
                Csr::from_triplets(3, 3, rows).unwrap(),
                Bounds::new(vec![0., 4., -6.], vec![0., f64::INFINITY, f64::INFINITY]).unwrap(),
                Bounds::nonnegative(3),
            )
            .unwrap();

            let mut hi = vec![f64::INFINITY; 3];
            let result = cap(&p, &[0, 1, 2], &mut [0.; 3], &mut hi, || false);

            if dependent {
                assert!(result.is_none());
                assert_eq!(hi, [f64::INFINITY; 3]);
            } else {
                result.unwrap();
                assert!(hi[2].is_finite() && hi[2] >= 8.);
                let r = solve_milp(&p, &[0, 1, 2], Settings::default(), 20).unwrap();
                assert_eq!(r.status, MilpStatus::Optimal);
                assert_eq!(r.incumbent.unwrap().objective, 8.);
            }
        }
    }

    #[test]
    fn shift_an_entire_tight_cycle_and_keep_the_cheapest_point() {
        // With t = -z the rows require x >= y+5 and y >= t+3,
        // with equality on the first difference. Every common shift
        // preserves those differences. A fixed cap on x alone is unsafe.
        let p = Problem::minimize(
            vec![1., 0., -1.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, -1.), (1, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::new(vec![5., 3.], vec![5., f64::INFINITY]).unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY],
                vec![f64::INFINITY, f64::INFINITY, -1.],
            )
            .unwrap(),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1, 2], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().x, [9., 4., -1.]);
    }

    #[test]
    fn worst_case_cover_needs_the_other_variables_lower_endpoints() {
        let p = Problem::maximize(
            vec![-1., -2., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 2.), (0, 1, 3.), (0, 2, -2.)]).unwrap(),
            Bounds::at_least(vec![5.5]).unwrap(),
            Bounds::new(vec![0., -4., 3.], vec![f64::INFINITY, f64::INFINITY, 4.]).unwrap(),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, -4.);
    }

    #[test]
    fn finite_representatives_preserve_enumerated_optima() {
        // Permute signs and prices, including cost-free directions.
        // Check every point in a larger box against the best point
        // in the representative box. All arithmetic here is integral.
        let mut seed = 915_u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (seed >> 16) % 4
        };

        for _ in 0..128 {
            let sign = if draw() % 2 == 0 { 1. } else { -1. };
            let costs = [draw(), draw(), draw()].map(f64::from);
            let (d, e, f) = (
                f64::from(draw()) - 1.,
                f64::from(draw()) - 1.,
                f64::from(draw()) + 1.,
            );
            let p = Problem::minimize(
                vec![costs[0], sign * costs[1], costs[2]],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, -sign),
                        (1, 1, sign),
                        (1, 2, -1.),
                        (2, 0, 2.),
                        (2, 2, 3.),
                    ],
                )
                .unwrap(),
                Bounds::at_least(vec![d, e, f]).unwrap(),
                Bounds::new(
                    vec![0., if sign < 0. { f64::NEG_INFINITY } else { 0. }, 0.],
                    vec![
                        f64::INFINITY,
                        if sign < 0. { 0. } else { f64::INFINITY },
                        f64::INFINITY,
                    ],
                )
                .unwrap(),
            )
            .unwrap();
            let mut lo = p.var_bounds().lower().to_vec();
            let mut hi = p.var_bounds().upper().to_vec();
            cap(&p, &[0, 1, 2], &mut lo, &mut hi, || false).unwrap();
            let mut full = f64::INFINITY;
            let mut restricted = f64::INFINITY;

            for i in 0..=16 {
                for j in 0..=16 {
                    for k in 0..=16 {
                        let (x, y, z) = (i as f64, j as f64, k as f64);

                        if x - y < d || y - z < e || 2. * x + 3. * z < f {
                            continue;
                        }
                        let value = x * costs[0] + y * costs[1] + z * costs[2];
                        full = full.min(value);

                        if x <= hi[0] && sign * y >= lo[1] && sign * y <= hi[1] && z <= hi[2] {
                            restricted = restricted.min(value);
                        }
                    }
                }
            }
            assert!(full.is_finite());
            assert_eq!(full, restricted);
        }
    }
}
