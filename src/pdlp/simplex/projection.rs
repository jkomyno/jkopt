//! Cyclic projections for feasibility trials and basis repair before a
//! terminal check. Only the original-model verifiers can accept a point.

use super::{Basic, Certificate, Instant, Problem, Settings, Simplex, certificate, kkt};
use crate::pdlp::Point;

const SWEEPS: usize = 256;

pub(in crate::pdlp) fn project_rows(problem: &Problem, trial: &mut [f64], inv: &[f64]) {
    project(problem, trial, inv, false);
}

fn project(problem: &Problem, trial: &mut [f64], inv: &[f64], balance: bool) {
    let matrix = problem.constraints();
    let vars = problem.var_bounds();
    let rows = problem.row_bounds();

    for i in 0..problem.num_rows() {
        let correction = |v: f64| v.clamp(rows.lower()[i], rows.upper()[i]) - v;
        let mut diff = correction(matrix.row_dot(i, trial));

        if balance {
            // Minimize the larger of the two predicted misses when
            // cancellation makes the two evaluation orders disagree.
            diff = diff.midpoint(correction(matrix.compensated_row_dot(i, trial)));
        }

        if diff == 0.0 {
            continue;
        }

        let (indices, values) = matrix.row(i);
        let norm = indices
            .iter()
            .zip(values)
            .map(|(&j, &a)| inv[j as usize] * a * a)
            .sum::<f64>();

        if norm > 0.0 {
            let step = diff / norm;

            // With a subnormal norm, an infinite step would turn even
            // a fixed coordinate into NaN through multiplication by zero.
            if !step.is_finite() {
                continue;
            }
            for (&j, &a) in indices.iter().zip(values) {
                let j = j as usize;
                trial[j] = (trial[j] + step * inv[j] * a).clamp(vars.lower()[j], vars.upper()[j]);
            }
        }
    }
}

fn inverse_norms(problem: &Problem, movable: impl Fn(usize) -> bool) -> Vec<f64> {
    let matrix = problem.constraints();

    let mut inv = vec![0.0; problem.num_vars()];

    for i in 0..problem.num_rows() {
        let (indices, values) = matrix.row(i);

        for (&j, &v) in indices.iter().zip(values) {
            inv[j as usize] += v * v;
        }
    }

    for (j, v) in inv.iter_mut().enumerate() {
        *v = if *v > 0.0 && movable(j) {
            v.recip()
        } else {
            0.0
        };
    }

    inv
}

// Extrapolate consecutive sweep outputs, never extrapolated inputs.
fn accelerated_sweep(
    problem: &Problem,
    trial: &mut [f64],
    inv: &[f64],
    previous: &mut [f64],
    k: usize,
    balance: bool,
) {
    let vars = problem.var_bounds();
    project(problem, trial, inv, balance);

    let beta = k as f64 / (k + 3) as f64;

    for (j, value) in trial.iter_mut().enumerate() {
        if inv[j] == 0.0 {
            continue;
        }

        let projected = *value;

        if k > 0 {
            *value = (projected + beta * (projected - previous[j]))
                .clamp(vars.lower()[j], vars.upper()[j]);
        }

        previous[j] = projected;
    }
}

// A globally small residual can still leave individual rows far outside
// tolerance. Keep the prices and accept a repair only against the full QP.
pub(in crate::pdlp) fn repair_qp(
    problem: &Problem,
    point: &Point,
    settings: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<(Vec<f64>, kkt::Kkt)> {
    let vars = problem.var_bounds();
    let inv = inverse_norms(problem, |j| vars.lower()[j] < vars.upper()[j]);
    let mut x = point.x.clone();
    let mut previous = x.clone();
    let mut products = kkt::Products::default();
    let limit = (*iterations / 4)
        .min(settings.iteration_limit - *iterations)
        .min(SWEEPS as u64);

    for k in 0..limit {
        if settings.expired(start) {
            return None;
        }

        accelerated_sweep(problem, &mut x, &inv, &mut previous, k as usize % 64, false);
        *iterations += 1;

        if (k + 1).is_power_of_two() || k + 1 == limit {
            let measured = kkt::evaluate(problem, &x, &point.y, &mut products);

            if measured.worst() <= settings.tolerance {
                return Some((x, measured));
            }
        }
    }

    None
}

// Relative row infeasibility as observed by a plain sparse matrix product.
pub(super) fn plain_residual(problem: &Problem, x: &[f64]) -> f64 {
    let rows = problem.row_bounds();
    let scale = super::super::scaling::bound_norm(rows.lower(), rows.upper());
    let sum = (0..problem.num_rows())
        .map(|i| {
            let v = problem.constraints().row_dot(i, x);
            (v - v.clamp(rows.lower()[i], rows.upper()[i])).powi(2)
        })
        .sum::<f64>();

    sum.sqrt() / (1. + scale)
}

impl Simplex {
    // Cyclic projections onto the row intervals with nonbasic variables
    // fixed. In the diagonal metric D_jj = ||A_j||², the projection
    // direction of row a is D⁻¹a. Clamp to the box after each correction.
    pub(super) fn project_basic(
        &self,
        problem: &Problem,
        trial: &mut [f64],
        balance: bool,
        mut done: impl FnMut(&[f64]) -> bool,
    ) {
        let inv = inverse_norms(problem, |j| self.status[j] == Basic);

        // On a poorly identified face momentum can oscillate. Replay plain
        // projections from the original point if the first pass fails.
        let initial = trial.to_vec();
        let mut previous = trial.to_vec();

        for k in 0..2 * SWEEPS {
            if k == SWEEPS {
                trial.copy_from_slice(&initial);
            }

            if k < SWEEPS {
                accelerated_sweep(problem, trial, &inv, &mut previous, k, balance);
            } else {
                project_rows(problem, trial, &inv);
            }

            if done(trial) {
                break;
            }
        }
    }

    // An infinite endpoint imposes a halfspace on the row prices. The
    // signed price of a lower-bounded variable must be nonnegative, and
    // conversely for an upper bound. Cycle through those projections on
    // the support of the candidate ray to repair cancellation errors.
    pub(super) fn project_ray(
        &self,
        problem: &Problem,
        bounds: &crate::Bounds,
        mut y: Vec<f64>,
        expired: impl Fn() -> bool,
    ) -> Option<Certificate> {
        let units = &self.matrix.scale[problem.num_vars()..];
        let rows = problem.row_bounds();

        for (v, d) in y.iter_mut().zip(units) {
            *v *= d;
        }

        let norm = y.iter().map(|v| v.abs()).fold(0.0, f64::max);

        for v in &mut y {
            if v.abs() < 1e-12 * norm {
                *v = 0.0;
            }
        }

        for _ in 0..64 {
            if expired() {
                break;
            }

            for j in 0..problem.num_vars() {
                let lower = bounds.lower()[j].is_finite();
                let upper = bounds.upper()[j].is_finite();

                if lower && upper {
                    continue;
                }

                let (indices, values) = self.matrix.columns.row(j);
                let mut price = 0.0;
                let mut magnitude = 0.0;
                let mut length = 0.0;

                for (&i, &a) in indices.iter().zip(values) {
                    let v = y[i as usize];

                    if v != 0.0 {
                        price += a * v;
                        magnitude += (a * v).abs();
                        length += a * a;
                    }
                }
                if length == 0.0 {
                    continue;
                }

                // Aim just inside one-sided constraints. The compensated
                // verifier still rejects any wrong sign, however small.
                let margin = 1e-14 * magnitude;
                let target = if lower {
                    price.max(margin)
                } else if upper {
                    price.min(-margin)
                } else {
                    0.0
                };

                if target != price {
                    let step = (target - price) / length;

                    for (&i, &a) in indices.iter().zip(values) {
                        let i = i as usize;

                        if y[i] != 0.0 {
                            y[i] += step * a;

                            if (y[i] < 0.0 && rows.upper()[i].is_infinite())
                                || (y[i] > 0.0 && rows.lower()[i].is_infinite())
                            {
                                y[i] = 0.0;
                            }
                        }
                    }
                }
            }

            let trial = y.iter().zip(units).map(|(v, d)| v / d).collect();

            if let Some(cert) = certificate::farkas(problem, bounds, trial) {
                return Some(cert);
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn balanced_projection_limits_both_row_errors_after_cancellation() {
        let p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(1, 4, (0..4).map(|j| (0, j, 1.))).unwrap(),
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::free(4),
        )
        .unwrap();

        let mut x = [1e16, 1., -1e16, -1.];
        assert_eq!(plain_residual(&p, &x), 1.);
        assert_eq!(p.constraints().compensated_row_dot(0, &x), 0.);
        project(&p, &mut x, &[0., 0., 0., 1.], true);
        assert_eq!(plain_residual(&p, &x), 0.5);
        assert_eq!(p.constraints().compensated_row_dot(0, &x), 0.5);
    }

    #[test]
    fn an_overflowing_step_preserves_fixed_coordinates() {
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1e-160)]).unwrap(),
            Bounds::equal_to(vec![2.]).unwrap(),
            Bounds::new(vec![1., 0.], vec![1., 1.]).unwrap(),
        )
        .unwrap();

        let mut point = [1., 0.5];
        project_rows(&p, &mut point, &[0., 1.]);
        assert_eq!(point, [1., 0.5]);
    }

    #[test]
    fn quadratic_repair_respects_the_budget_and_rechecks_stationarity() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![2.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap())
        .unwrap();

        let options = Settings {
            iteration_limit: 9,
            ..Settings::default()
        };

        let mut point = Point::zero(&p);
        let mut used = 8;
        assert!(repair_qp(&p, &point, &options, Instant::now(), &mut used).is_none());
        assert_eq!(used, 9);
        point.y[0] = 2.;
        assert!(repair_qp(&p, &point, &options, Instant::now(), &mut used).is_none());
        used = 8;
        let (x, checked) = repair_qp(&p, &point, &options, Instant::now(), &mut used).unwrap();
        assert_eq!(x, [2.]);
        assert_eq!(checked.worst(), 0.);
        assert_eq!(used, 9);
    }

    #[test]
    fn accelerates_nearly_parallel_rows_and_can_replay_plain_sweeps() {
        let lp = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.4)]).unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();
        let mut simplex = Simplex::new(&lp).unwrap();
        simplex.status[..2].fill(Basic);

        let mut point = [1., 0.];
        let mut first = [0.; 2];
        let mut sweeps = 0;
        let mut reached = false;
        simplex.project_basic(&lp, &mut point, false, |x| {
            sweeps += 1;

            if sweeps == 1 {
                first.copy_from_slice(x);
            }

            if sweeps <= SWEEPS {
                reached |= (0..2).all(|i| lp.constraints().row_dot(i, x).abs() < 1e-5);
            }
            // Simulate a gap check that rejects the extrapolated points.
            sweeps == SWEEPS + 1
        });
        assert!(reached);
        assert_eq!(point, first);
    }

    #[test]
    fn row_projections_keep_the_nonbasic_endpoint_fixed() {
        let lp = Problem::maximize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![6.]).unwrap(),
            Bounds::new(vec![0., 2.], vec![5., 4.]).unwrap(),
        )
        .unwrap();
        let mut simplex = Simplex::new(&lp).unwrap();
        let result = simplex.solve(&lp, &crate::Settings::default());
        assert_eq!(result.x, [2., 2.]);
        let mut point = [2.01, 2.];
        simplex.project_basic(&lp, &mut point, false, |_| true);
        assert_eq!(point, [2., 2.]);
    }

    #[test]
    fn repairs_a_wrong_sign_after_cancellation_on_an_unbounded_column() {
        // x = 2 and -3x = -3 contradict each other. With x >= 0,
        // the rounded multiplier 1/3 leaves Aᵀy very slightly positive.
        let lp = Problem::minimize(
            vec![0.],
            Csr::from_triplets(2, 1, [(0, 0, 1.), (1, 0, -3.)]).unwrap(),
            Bounds::equal_to(vec![2., -3.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let simplex = Simplex::new(&lp).unwrap();
        let y = vec![1., 1. / 3.];
        assert!(!Certificate::Infeasible { y: y.clone() }.verify(&lp));
        let proof = simplex
            .project_ray(&lp, lp.var_bounds(), y, || false)
            .unwrap();
        assert!(proof.verify(&lp));
    }
}
