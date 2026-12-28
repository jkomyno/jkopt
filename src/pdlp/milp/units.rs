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

fn restore(p: &Problem, stop: impl Fn() -> bool) -> Option<Problem> {
    let rows = p.row_bounds();
    let mut changed = None;
    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let a = p.constraints().row(i).1;
        let s = shift(a);
        let reverse = flip(a, rows.lower()[i], rows.upper()[i]);
        if s == 0 && !reverse {
            continue;
        }
        let scale = 2f64.powi(s);
        if !a
            .iter()
            .copied()
            .chain([rows.lower()[i], rows.upper()[i]])
            .all(|v| v * scale / scale == v)
        {
            continue;
        }
        let (matrix, lo, hi) = changed.get_or_insert_with(|| {
            (
                p.constraints().clone(),
                rows.lower().to_vec(),
                rows.upper().to_vec(),
            )
        });
        let scale = if reverse {
            std::mem::swap(&mut lo[i], &mut hi[i]);
            -scale
        } else {
            scale
        };
        for v in matrix.row_mut(i).1 {
            *v *= scale;
        }
        lo[i] *= scale;
        hi[i] *= scale;
    }
    let (a, lo, hi) = changed?;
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
