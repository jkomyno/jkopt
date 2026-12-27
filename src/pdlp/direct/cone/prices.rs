//! Equality price recovery at a feasible origin on large affine cone models.

use super::{
    Instant, MAX_REFINEMENT_VALUES, MAX_SYSTEM, Point, Problem, Settings, kkt, trial,
    trial_exhausted,
};

// At a feasible zero point, prices on homogeneous equality rows do
// not change the objective gap. Fit Eᵀy to the signed costs by conjugate
// gradients on E Eᵀ, using the row squared norms as a preconditioner.
// Fixed columns have no stationarity restriction, so omit them from E.
fn homogeneous_prices(
    p: &Problem,
    settings: &Settings,
    used: &mut u64,
    stop: impl Fn() -> bool,
) -> Option<Point> {
    struct Row {
        index: usize,
        inverse: f64,
        residual: f64,
        direction: f64,
    }

    // One point and at most four additional scalars per row. The row
    // storage is released before evaluating the original residuals.
    if p.num_vars().saturating_add(p.num_rows()) > MAX_REFINEMENT_VALUES / 5
        || *used >= settings.iteration_limit / 2
        || stop()
    {
        return None;
    }

    let vars = p.var_bounds();
    let fixed = |j| vars.lower()[j] == 0. && vars.upper()[j] == 0.;
    let bounds = p.row_bounds();
    let matrix = p.constraints();
    let mut rows = Vec::with_capacity(p.num_rows());
    let mut rho = 0.;

    for index in 0..p.num_rows() {
        if index.is_multiple_of(4096) && stop() {
            return None;
        }
        if bounds.lower()[index] != 0. || bounds.upper()[index] != 0. {
            continue;
        }

        let (cols, values) = matrix.row(index);
        let mut square = 0.;
        let mut residual = 0.;

        for (&col, &value) in cols.iter().zip(values) {
            let j = col as usize;

            if !fixed(j) {
                square += value * value;
                residual += value * p.objective()[j];
            }
        }

        if square == 0. {
            continue;
        }

        if !square.is_normal() {
            return None;
        }

        residual *= p.sense().sign();
        let inverse = square.recip();
        let direction = residual * inverse;
        rho += residual * direction;
        rows.push(Row {
            index,
            inverse,
            residual,
            direction,
        });
    }

    if rho <= 0. || !rho.is_finite() || stop() {
        return None;
    }

    // Use x as workspace for Eᵀd and restore the zero primal afterwards.
    let mut point = Point::zero(p);
    let mut completed = false;

    // Allow a second batch while the preconditioned residual is
    // decreasing. Check the original problem before accepting a price.
    let batch = settings.check_every as usize;
    let initial = rho;

    'steps: for k in 0..rows.len().min(batch.saturating_mul(2)) {
        if k == batch && (rho >= initial || rho <= settings.tolerance.powi(2) * initial) {
            break;
        }

        if *used >= settings.iteration_limit / 2 || stop() {
            break;
        }

        *used += 1;
        settings.report(*used);

        point.x.fill(0.);

        for (i, row) in rows.iter().enumerate() {
            if i.is_multiple_of(4096) && stop() {
                break 'steps;
            }

            if row.direction != 0. {
                let (cols, values) = matrix.row(row.index);

                for (&col, &value) in cols.iter().zip(values) {
                    point.x[col as usize] += row.direction * value;
                }
            }
        }

        let mut square = 0.;

        for (j, value) in point.x.iter_mut().enumerate() {
            if j.is_multiple_of(4096) && stop() {
                break 'steps;
            }

            if fixed(j) {
                *value = 0.;
            }

            square += *value * *value;
        }

        let alpha = rho / square;

        if !alpha.is_finite() || alpha <= 0. {
            break;
        }

        let mut next = 0.;

        for (i, row) in rows.iter_mut().enumerate() {
            if i.is_multiple_of(4096) && stop() {
                break 'steps;
            }

            row.residual -= alpha * matrix.row_dot(row.index, &point.x);
            next += row.residual * (row.residual * row.inverse);
        }

        let beta = next / rho;

        if !beta.is_finite() || stop() {
            break;
        }

        // Do not publish a partially updated price if an earlier sweep
        // ran out of time. Cancellation can discard this trial entirely.
        for (i, row) in rows.iter_mut().enumerate() {
            if i.is_multiple_of(4096) && settings.cancelled() {
                return None;
            }

            point.y[row.index] += alpha * row.direction;
            row.direction = row.residual * row.inverse + beta * row.direction;
        }

        completed = true;
        rho = next;

        if rho == 0. {
            break;
        }
    }

    point.x.fill(0.);
    completed.then_some(point)
}

pub(in crate::pdlp) fn solve_with_origin(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    center: &Point,
    initial: Option<kkt::Kkt>,
    partial: &mut Option<(Point, kkt::Kkt)>,
) -> Option<Point> {
    let dimensions = p.num_vars().saturating_add(p.num_rows());
    let origin = initial.filter(|check| {
        partial.is_none()
            && settings.time_limit.is_some()
            && dimensions > MAX_SYSTEM
            && dimensions <= MAX_REFINEMENT_VALUES / 5
            && p.quadratic().is_none()
            && !p.cones().is_empty()
            && check.primal == 0.
            && check.gap == 0.
            && check.dual.is_finite()
            && check.dual > settings.tolerance
            && !settings.expired(start)
            && center.x.iter().chain(&center.y).all(|&v| v == 0.)
    });
    let Some(check) = origin else {
        return super::solve(p, settings, start, used, partial);
    };

    let point = trial(p, settings, start, used, partial, true);

    if point.is_some() || partial.is_some() {
        return point;
    }

    // Check the shared time reserve during sweeps. The iteration cap is
    // checked between steps so the last charged step can finish.
    let before = *used;
    let point = homogeneous_prices(p, settings, used, || {
        trial_exhausted(settings, start.elapsed(), before, true)
    })?;

    if settings.expired(start) {
        return None;
    }

    let candidate = kkt::evaluate(p, &point.x, &point.y, &mut kkt::Products::default());

    if !settings.expired(start)
        && candidate.primal == 0.
        && candidate.gap == 0.
        && candidate.global_dual <= check.global_dual
        && candidate.dual < check.dual
    {
        if candidate.dual <= settings.tolerance {
            return Some(point);
        }

        *partial = Some((point, candidate));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, SecondOrderCone};

    fn origin_problem() -> Problem {
        // max 2x subject to x - z = 0, z = 0, x <= 1, |z| <= 1.
        // A fixed zero column contributes no stationarity restriction.
        Problem::maximize(
            vec![2., 0., 0.],
            Csr::from_triplets(
                5,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, -1.),
                    (0, 2, 1e190),
                    (1, 1, 1.),
                    (2, 0, 1.),
                    (4, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    0.,
                    0.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0., 0., 1., f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0.],
                vec![f64::INFINITY, f64::INFINITY, 0.],
            )
            .unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(3, vec![1., 0.]).unwrap()])
        .unwrap()
    }

    #[test]
    fn origin_prices_use_only_homogeneous_rows_and_respect_objective_sign() {
        let p = origin_problem();
        let mut used = 3;
        let point = homogeneous_prices(&p, &Settings::default(), &mut used, || false).unwrap();
        assert_eq!(used, 5);
        assert_eq!(point.x, [0.; 3]);
        assert_eq!(point.y, [-2., -2., 0., 0., 0.]);
        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert_eq!(check.worst(), 0.);
    }

    #[test]
    fn origin_prices_reserve_iterations_and_keep_only_completed_steps() {
        let p = origin_problem();
        let control = crate::Control::new();
        let mut settings = Settings {
            iteration_limit: 2,
            control: Some(control.clone()),
            ..Settings::default()
        };

        let mut used = 0;
        let first = homogeneous_prices(&p, &settings, &mut used, || false).unwrap();
        assert_eq!(used, 1);
        assert_eq!(first.y, [-1., 0., 0., 0., 0.]);
        let check = kkt::evaluate(&p, &first.x, &first.y, &mut kkt::Products::default());
        assert_eq!(check.primal, 0.);
        assert_eq!(check.gap, 0.);
        assert!(check.dual > settings.tolerance && check.dual < 2. / 3.);
        assert!(homogeneous_prices(&p, &settings, &mut used, || false).is_none());
        assert_eq!(used, 1);

        settings.iteration_limit = 16;
        used = 0;
        let interrupted = homogeneous_prices(&p, &settings, &mut used, || {
            control.progress().iterations >= 2
        })
        .unwrap();
        assert_eq!(used, 2);
        assert_eq!(interrupted.x, first.x);
        assert_eq!(interrupted.y, first.y);

        control.cancel();
        assert!(homogeneous_prices(&p, &settings, &mut used, || settings.cancelled()).is_none());
        assert_eq!(used, 2);
    }

    #[test]
    fn origin_prices_decline_unusable_equalities_without_charging_iterations() {
        for a in [0., 1e-190, 1e190] {
            let p = Problem::minimize(
                vec![1.],
                Csr::from_triplets(2, 1, [(0, 0, a), (1, 0, 1.)]).unwrap(),
                Bounds::new(vec![0., 1.], vec![0., 1.]).unwrap(),
                Bounds::free(1),
            )
            .unwrap();

            let mut used = 0;
            assert!(homogeneous_prices(&p, &Settings::default(), &mut used, || false).is_none());
            assert_eq!(used, 0);
        }
    }

    #[test]
    fn origin_prices_propagate_across_linked_equalities() {
        // On the chain x_i = x_{i+1}, k steps spread a unit cost evenly
        // over the first k+1 variables. A separate pair stays unpriced.
        let n = 12;
        let mut cost = vec![0.; n + 2];
        cost[0] = 1.;
        let chain = (0..n - 1).flat_map(|i| [(i, i, 1.), (i, i + 1, -1.)]);
        let separate = [(n - 1, n, 1.), (n - 1, n + 1, -1.)];
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(n, n + 2, chain.chain(separate)).unwrap(),
            Bounds::equal_to(vec![0.; n]).unwrap(),
            Bounds::free(n + 2),
        )
        .unwrap();

        for k in 1..n {
            let settings = Settings {
                iteration_limit: 2 * k as u64,
                check_every: k.div_ceil(2) as u32,
                ..Settings::default()
            };

            let mut used = 0;
            let point = homogeneous_prices(&p, &settings, &mut used, || false).unwrap();
            assert_eq!(used, k as u64);

            for (i, &price) in point.y.iter().enumerate() {
                let expected = k.saturating_sub(i) as f64 / (k + 1) as f64;
                assert!((price - expected).abs() < 1e-14);
            }

            let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
            assert_eq!(check.primal, 0.);
            assert_eq!(check.gap, 0.);
            assert!((check.dual - 0.5 / ((k + 1) as f64).sqrt()).abs() < 1e-14);
        }

        let mut settings = Settings {
            check_every: 2,
            ..Settings::default()
        };

        for (tolerance, steps) in [(1e-6, 4), (0.5, 2)] {
            settings.tolerance = tolerance;
            let mut used = 0;
            homogeneous_prices(&p, &settings, &mut used, || false).unwrap();
            assert_eq!(used, steps);
        }
    }
}
