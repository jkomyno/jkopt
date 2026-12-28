//! Recover common units before identifying integer structure. A
//! positive power of two preserves the feasible set exactly if all
//! coefficients and both bounds round-trip. No coefficients are
//! rounded to nearby integers.

use super::{
    Bounds, Instant, MilpError, MilpSolution, MilpStatus, Origin, Problem, Progress, Settings,
    candidate, search, with_rows,
};

fn shift(values: &[f64]) -> i32 {
    let mut common = i32::MAX;
    let mut atom = i32::MAX;

    for &v in values {
        let bits = v.abs().to_bits();
        let exp = (bits >> 52) as i32 - 1023;

        if exp == -1023 {
            return 0;
        }

        let mantissa = (bits & ((1 << 52) - 1)) | (1 << 52);
        let unit = exp - 52 + mantissa.trailing_zeros() as i32;
        common = common.min(unit);

        if unit == exp {
            atom = atom.min(exp);
        }
    }
    // With non-dyadic input data a common integral scale can be
    // enormous. Prefer a single unit coefficient in that case.
    for scale in [common, atom] {
        if (-10..=10).contains(&scale) {
            return -scale;
        }
    }
    0
}

// Prefer nonnegative loads, then upper inequalities. For a homogeneous
// equality, keep an isolated output on the positive side when possible.
fn flip(a: &[f64], lo: f64, hi: f64) -> bool {
    if a.is_empty() {
        return false;
    }

    let positives = a.iter().filter(|&&v| v > 0.).count();

    if positives == 0 || positives == a.len() {
        return positives == 0;
    }

    if lo != hi {
        return !hi.is_finite() && lo.is_finite();
    }
    if lo != 0. {
        return lo < 0.;
    }

    let negatives = a.len() - positives;
    positives > negatives || (positives == negatives && a[0] < 0.)
}

fn scale(a: &[f64], lo: f64, hi: f64) -> f64 {
    let factor = 2f64.powi(shift(a));
    let safe = factor == 1.
        || a.iter()
            .copied()
            .chain([lo, hi])
            .all(|v| v * factor / factor == v);

    let factor = if safe { factor } else { 1. };

    if flip(a, lo, hi) { -factor } else { factor }
}

fn restore(p: &Problem, stop: impl Fn() -> bool) -> Option<Problem> {
    let a = p.constraints();
    let bounds = p.row_bounds();
    let m = a.nrows();
    let mut rows = Vec::with_capacity(m);
    let mut changed = false;

    for i in 0..m {
        if i % 256 == 0 && stop() {
            return None;
        }
        let factor = scale(a.row(i).1, bounds.lower()[i], bounds.upper()[i]);
        changed |= factor != 1.;
        rows.push((i, factor));
    }

    let sides = |(i, scale): (usize, f64)| {
        let l = bounds.lower()[i] * scale;
        let h = bounds.upper()[i] * scale;

        if scale > 0. { (l, h) } else { (h, l) }
    };

    // Compare the entire normalized rows. One differing bit in a
    // coefficient or endpoint can change the set of feasible points.
    let compare = |&left: &(usize, f64), &right: &(usize, f64)| {
        let (i, u) = left;
        let (j, v) = right;
        let (x, b) = a.row(i);
        let (y, c) = a.row(j);

        x.cmp(y)
            .then_with(|| sides(left).partial_cmp(&sides(right)).unwrap())
            .then_with(|| {
                b.iter()
                    .map(|x| x * u)
                    .partial_cmp(c.iter().map(|y| y * v))
                    .unwrap()
            })
    };
    rows.sort_unstable_by(|x, y| compare(x, y).then(x.0.cmp(&y.0)));
    rows.dedup_by(|x, y| compare(x, y).is_eq());

    if !changed && rows.len() == m || stop() {
        return None;
    }

    rows.sort_unstable_by_key(|r| r.0);

    let nnz = rows.iter().map(|r| a.row(r.0).0.len()).sum();
    let mut lo = Vec::with_capacity(rows.len());
    let mut hi = Vec::with_capacity(rows.len());
    let mut ptr = Vec::with_capacity(rows.len() + 1);
    let mut cols = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);

    ptr.push(0);

    for &(i, factor) in &rows {
        if lo.len() % 256 == 0 && stop() {
            return None;
        }

        let (l, h) = sides((i, factor));
        lo.push(l);
        hi.push(h);

        let (indices, input) = a.row(i);
        cols.extend_from_slice(indices);
        values.extend(input.iter().map(|v| v * factor));
        ptr.push(cols.len() as u32);
    }
    let a = crate::Csr::from_raw_parts(rows.len(), a.ncols(), ptr, cols, values).ok()?;
    with_rows(p, a, Bounds::new(lo, hi).ok()?)
}

pub(super) fn trial(
    problem: &Problem,
    ids: &[usize],
    settings: &Settings,
    start: Instant,
    node_limit: u64,
    prior: &MilpSolution,
    report: &dyn Fn(Progress),
) -> Result<Option<MilpSolution>, MilpError> {
    let Some(normal) = restore(problem, || settings.expired(start)) else {
        return Ok(None);
    };

    let setup = start.elapsed();
    let mut trial = settings.clone();
    trial.iteration_limit -= prior.iterations;
    trial.time_limit = settings.time_limit.map(|t| t.saturating_sub(setup));
    let answer = search(
        &normal,
        ids,
        trial,
        node_limit - prior.nodes,
        &|mut progress| {
            progress.nodes += prior.nodes;
            progress.iterations += prior.iterations;
            report(progress);
        },
        Origin::Recognition,
    )?;

    // Feasibility tolerances are absolute in the original row units.
    Ok(Some(answer.postsolve(start, setup, |point| {
        candidate(problem, point.x, ids, settings.tolerance.min(1e-8))
            .filter(|p| p.objective == point.objective)
    })))
}

// Keep the earliest verified point time, the cheaper assignment and
// both attempts' LP charges. Only a completed proof can end the solve.
pub(super) fn merge(
    result: &mut MilpSolution,
    mut trial: MilpSolution,
    sign: f64,
    bound: &mut f64,
) -> bool {
    result.nodes += trial.nodes;
    result.iterations += trial.iterations;

    if trial.status == MilpStatus::Infeasible && result.incumbent.is_none() {
        result.status = MilpStatus::Infeasible;
        return true;
    }

    let Some(point) = &trial.incumbent else {
        return false;
    };

    if result
        .incumbent
        .as_ref()
        .is_some_and(|old| sign * old.objective < sign * point.objective)
    {
        return false;
    }

    trial.first_incumbent_time = result.first_incumbent_time.or(trial.first_incumbent_time);

    if trial.status == MilpStatus::Optimal {
        trial.nodes = result.nodes;
        trial.iterations = result.iterations;
        *result = trial;
        return true;
    }

    result.incumbent = trial.incumbent;
    result.first_incumbent_time = trial.first_incumbent_time;

    if let Some(b) = trial.best_bound {
        *bound = bound.max(sign * b);
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn only_identical_scaled_rows_collapse() {
        let special = 2.0_f64.next_up();
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(
                6,
                2,
                [
                    (0, 0, 1.),
                    (0, 1, 2.),
                    (1, 0, 1.),
                    (1, 1, special),
                    (2, 0, -4.),
                    (2, 1, -8.),
                    (3, 0, 1.),
                    (3, 1, 2.),
                    (4, 0, 1.),
                    (4, 1, 2.),
                    (5, 0, 1.),
                    (5, 1, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., -8., 0., 1., 0.],
                vec![2., 2., 0., special, 2., 2.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        let q = restore(&p, || false).unwrap();
        assert_eq!(
            q.constraints().values(),
            &[1., 2., 1., special, 1., 2., 1., 2.]
        );
        assert_eq!(q.row_bounds().lower(), &[0., 0., 0., 1.]);
        assert_eq!(q.row_bounds().upper(), &[2., 2., special, 2.]);
        assert!(restore(&q, || false).is_none());
    }

    #[test]
    fn signs_are_consistent_and_idempotent() {
        for (row, lo, hi) in [
            ([-2., 3., 1.], -3., f64::INFINITY),
            ([2., -3., 1.], 0., 0.),
            ([2., 3., 1.], 2., f64::INFINITY),
            ([-2., -3., 1.], -2., -2.),
        ] {
            let reversed = row.map(|v| -v);
            assert_ne!(flip(&row, lo, hi), flip(&reversed, -hi, -lo));
        }
    }

    #[test]
    fn charge_unfinished_trials_and_keep_the_earliest_point() {
        use crate::Incumbent;
        use std::time::Duration;
        let result = |cost, ms| {
            let time = Duration::from_millis(ms);
            let mut r = MilpSolution::presolve(MilpStatus::NodeLimit, time);
            r.nodes = 2;
            r.iterations = 11;
            r.first_incumbent_time = Some(time);
            r.incumbent = Some(Incumbent {
                x: vec![cost],
                objective: cost,
                violation: 0.,
            });
            r
        };
        let mut r = result(9., 1);
        let mut bound = -12.;

        for (price, best) in [(7., 9.), (10., 10.)] {
            let mut trial = result(price, 2);
            trial.best_bound = Some(11.);
            assert!(!merge(&mut r, trial, -1., &mut bound));
            assert_eq!(r.incumbent.as_ref().unwrap().objective, best);
        }
        assert_eq!(bound, -11.);
        let mut solved = result(11., 3);
        solved.status = MilpStatus::Optimal;
        solved.best_bound = Some(11.);
        assert!(merge(&mut r, solved, -1., &mut bound));
        assert_eq!(r.first_incumbent_time, Some(Duration::from_millis(1)));
        assert_eq!((r.nodes, r.iterations), (8, 44));
    }

    #[test]
    fn units_preserve_every_exact_coefficient_and_skip_lossy_scaling() {
        let tiny = f64::from_bits(1);
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(
                4,
                2,
                [
                    (0, 0, -0.5),
                    (0, 1, 1.5),
                    (1, 0, 10.),
                    (1, 1, 6.),
                    (2, 0, 4.),
                    (2, 1, -1.2),
                    (3, 0, 8.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., -16., f64::NEG_INFINITY, tiny],
                vec![2.5, 26., f64::INFINITY, 8.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 2], vec![2.; 2]).unwrap(),
        )
        .unwrap();
        let q = restore(&p, || false).unwrap();
        assert_eq!(q.constraints().values(), &[-1., 3., 5., 3., 1., -0.3, 8.]);
        assert_eq!(q.row_bounds().lower(), &[0., -8., f64::NEG_INFINITY, tiny]);
        assert_eq!(q.row_bounds().upper(), &[5., 13., f64::INFINITY, 8.]);
        assert!(restore(&p, || true).is_none());
        assert!(restore(&q, || false).is_none());
    }
}
