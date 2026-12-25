//! Exercise the nonlinear solver through its public callbacks.

use std::time::Duration;

use jkopt::{Bounds, Control, Nlp, SqpError, SqpSettings, SqpSolution, SqpStatus, solve_nlp};

type Jacobian = Vec<(usize, usize, f64)>;

fn converged(nlp: &dyn Nlp, x: &[f64], rows: Bounds, vars: Bounds) -> SqpSolution {
    let settings = SqpSettings::default();
    let tolerance = settings.tolerance;
    let result = solve_nlp(nlp, x, &rows, &vars, settings).unwrap();
    assert_eq!(result.status, SqpStatus::Converged, "{result:?}");
    assert!(
        result.kkt_residual <= tolerance && result.violation <= tolerance,
        "{result:?}"
    );

    result
}

struct Rosenbrock;

impl Nlp for Rosenbrock {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        (1. - x[0]).powi(2) + 100. * (x[1] - x[0].powi(2)).powi(2)
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], _: &mut Jacobian) {
        grad[2..].fill(0.);
        grad[1] = 200. * (x[1] - x[0].powi(2));
        grad[0] = 2. * (x[0] - 1.) - 2. * x[0] * grad[1];
    }
}

#[test]
fn stationary_start_needs_no_dense_sqp_matrix() {
    // Rosenbrock is constant in the extra coordinates. Materializing
    // the initial dense approximation here would request 20 GB.
    let x = vec![1.; 50_000];
    let r = converged(&Rosenbrock, &x, Bounds::free(0), Bounds::free(x.len()));
    assert_eq!(r.iterations, 0);
    assert_eq!(r.x, x);
}

#[test]
fn rosenbrock_from_the_far_side_of_the_valley() {
    let r = converged(&Rosenbrock, &[-1.2, 1.], Bounds::free(0), Bounds::free(2));
    assert!(
        r.objective < 1e-10 && r.x.iter().all(|v| (v - 1.).abs() < 1e-5),
        "{r:?}"
    );
}

#[test]
fn rosenbrock_at_an_active_upper_bound() {
    let vars = Bounds::new(vec![-2., -2.], vec![0.8, 2.]).unwrap();
    let r = converged(&Rosenbrock, &[-1.2, 1.], Bounds::free(0), vars);
    assert!(
        (r.x[0] - 0.8).abs() < 1e-6 && (r.x[1] - 0.64).abs() < 1e-5,
        "{r:?}"
    );
    assert!((r.objective - 0.04).abs() < 1e-6);
}

struct Hs71;

impl Nlp for Hs71 {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        rows[0] = x.iter().product();
        rows[1] = x.iter().map(|v| v * v).sum();
        x[0] * x[3] * (x[0] + x[1] + x[2]) + x[2]
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        let sum = x[0] + x[1] + x[2];
        grad.copy_from_slice(&[
            x[3] * (sum + x[0]),
            x[0] * x[3],
            x[0] * x[3] + 1.,
            x[0] * sum,
        ]);
        let product: f64 = x.iter().product();

        for (i, &v) in x.iter().enumerate() {
            jac.extend([(0, i, product / v), (1, i, 2. * v)]);
        }
    }
}

#[test]
fn hs71_product_and_sphere_with_bounds() {
    let rows = Bounds::new(vec![25., 40.], vec![f64::INFINITY, 40.]).unwrap();
    let vars = Bounds::new(vec![1.; 4], vec![5.; 4]).unwrap();
    let r = converged(&Hs71, &[1., 5., 5., 1.], rows, vars);
    assert!((r.objective - 17.01401729).abs() < 1e-5, "{r:?}");

    for (v, want) in r.x.iter().zip([1., 4.74299964, 3.82114998, 1.37940829]) {
        assert!((v - want).abs() < 1e-4, "{r:?}");
    }

    assert!(r.y[0] > 0.);
}

struct Square;

impl Nlp for Square {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        rows[0] = x[0] * x[0];
        x[0] * x[0]
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        grad[0] = 2. * x[0];
        jac.push((0, 0, grad[0]));
    }
}

#[test]
fn elastic_step_recovers_from_an_impossible_linearization() {
    // At 0.1, the linearization of x² = 1 requires x = 5.05 outside the box.
    let r = converged(
        &Square,
        &[0.1],
        Bounds::equal_to(vec![1.]).unwrap(),
        Bounds::new(vec![0.], vec![2.]).unwrap(),
    );
    assert!((r.x[0] - 1.).abs() < 1e-6, "{r:?}");
}

// Semi-implicit Euler for a unit pendulum at rest. Each pair stores
// the next angle and the torque applied over this interval.
struct Pendulum;

const HORIZON: usize = 6;
const INITIAL: f64 = 0.6;
const DT: f64 = 0.25;

impl Nlp for Pendulum {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let (mut prev, mut angle) = (INITIAL, INITIAL);
        let mut cost = 0.;

        for (row, &[next, u]) in rows.iter_mut().zip(x.as_chunks::<2>().0) {
            *row = next - 2. * angle + prev + DT * DT * (angle.sin() - u);
            cost += next * next + 0.05 * u * u;
            (prev, angle) = (angle, next);
        }

        cost
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for t in 0..HORIZON {
            let j = 2 * t;
            grad[j] = 2. * x[j];
            grad[j + 1] = 0.1 * x[j + 1];
            jac.extend([(t, j, 1.), (t, j + 1, -DT * DT)]);

            if t > 0 {
                jac.push((t, j - 2, -2. + DT * DT * x[j - 2].cos()));
            }
            if t > 1 {
                jac.push((t, j - 4, 1.));
            }
        }
    }
}

#[test]
fn pendulum_nmpc_beats_zero_torque_and_replays() {
    let vars = Bounds::new([-3., -1.].repeat(HORIZON), [3., 1.].repeat(HORIZON)).unwrap();
    let rows = Bounds::equal_to(vec![0.; HORIZON]).unwrap();
    let r = converged(&Pendulum, &[0.; 2 * HORIZON], rows, vars);
    let (mut angle, mut velocity) = (INITIAL, 0.);
    let (mut free, mut speed) = (INITIAL, 0.);
    let mut baseline = 0.;

    for &[next, torque] in r.x.as_chunks::<2>().0 {
        assert!(torque.abs() <= 1.);
        velocity += DT * (torque - angle.sin());
        angle += DT * velocity;
        assert!((angle - next).abs() < 1e-5, "{r:?}");
        speed -= DT * free.sin();
        free += DT * speed;
        baseline += free * free;
    }
    assert!(r.objective < 0.9 * baseline, "{r:?} vs {baseline}");
}

#[test]
fn limits_and_cancellation_preserve_the_last_point() {
    let control = Control::new();
    let run = |settings| {
        solve_nlp(
            &Rosenbrock,
            &[-1.2, 1.],
            &Bounds::free(0),
            &Bounds::free(2),
            settings,
        )
        .unwrap()
    };

    let mut settings = SqpSettings {
        control: Some(control.clone()),
        iteration_limit: 1,
        ..SqpSettings::default()
    };
    let r = run(settings.clone());
    assert_eq!(r.status, SqpStatus::IterationLimit);
    assert_eq!(r.iterations, 1);
    assert_eq!(control.progress().iterations, 1);
    assert!(r.objective < 24.2);
    control.cancel();

    let cancelled = run(settings.clone());
    assert_eq!(cancelled.status, SqpStatus::Interrupted);
    assert_eq!(cancelled.x, [-1.2, 1.]);
    assert_eq!(control.progress().iterations, 0);
    control.reset();

    settings.time_limit = Some(Duration::ZERO);
    assert_eq!(run(settings).status, SqpStatus::TimeLimit);
    let stalled = run(SqpSettings {
        step_tolerance: 1e3,
        ..SqpSettings::default()
    });
    assert_eq!(stalled.status, SqpStatus::StepTooSmall);
    assert!(stalled.kkt_residual > 1.);
}

#[test]
fn invalid_inputs_are_errors() {
    let run = |x: &[f64], settings| {
        solve_nlp(&Rosenbrock, x, &Bounds::free(0), &Bounds::free(2), settings)
    };

    for x in [&[][..], &[1.], &[0., f64::NAN]] {
        assert_eq!(run(x, SqpSettings::default()), Err(SqpError::InvalidStart));
    }

    for tolerance in [0., -1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            run(
                &[0., 0.],
                SqpSettings {
                    tolerance,
                    ..SqpSettings::default()
                }
            ),
            Err(SqpError::InvalidTolerance)
        );
    }

    assert_eq!(
        run(&[f64::MAX, 0.], SqpSettings::default()),
        Err(SqpError::NonFiniteEvaluation)
    );
}

#[test]
fn cancellation_during_line_search_discards_the_trial() {
    struct Cancel(Control);

    impl Nlp for Cancel {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            if x[0] != 1. {
                self.0.cancel();
            }
            0.5 * x[0] * x[0]
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], _: &mut Jacobian) {
            grad[0] = x[0];
        }
    }

    let control = Control::new();
    let settings = SqpSettings {
        control: Some(control.clone()),
        ..SqpSettings::default()
    };
    let r = solve_nlp(
        &Cancel(control),
        &[1.],
        &Bounds::free(0),
        &Bounds::free(1),
        settings,
    )
    .unwrap();
    assert_eq!(r.status, SqpStatus::Interrupted);
    assert_eq!(r.iterations, 0);
    assert_eq!(r.x, [1.]);
    assert_eq!(r.objective, 0.5);
}

#[test]
fn bad_jacobian_and_missing_gradient_are_rejected() {
    struct Invalid;

    impl Nlp for Invalid {
        fn values(&self, _: &[f64], rows: &mut [f64]) -> f64 {
            rows.fill(0.);
            0.
        }

        fn derivatives(&self, x: &[f64], _: &mut [f64], jac: &mut Jacobian) {
            if x[0] > 0. {
                jac.push((0, x.len(), 1.));
            }
        }
    }

    let run = |v| {
        solve_nlp(
            &Invalid,
            &[v],
            &Bounds::nonnegative(1),
            &Bounds::free(1),
            SqpSettings::default(),
        )
    };
    assert!(matches!(run(1.), Err(SqpError::Jacobian(_))));
    assert_eq!(run(0.), Err(SqpError::NonFiniteEvaluation));
}

#[test]
fn unconstrained_step_can_exceed_the_dense_entry_limit() {
    struct Sphere;

    impl Nlp for Sphere {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            0.5 * x.iter().map(|v| v * v).sum::<f64>()
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], _: &mut Jacobian) {
            grad.copy_from_slice(x);
        }
    }

    let x = vec![1.; 70_000];
    let r = converged(&Sphere, &x, Bounds::free(0), Bounds::free(x.len()));
    assert_eq!(r.iterations, 1);
    assert_eq!(r.objective, 0.);
}

#[test]
fn rotated_circles_and_disks_recover_multipliers_across_scales() {
    struct Circle {
        direction: [f64; 2],
        scale: f64,
        cost: f64,
    }

    impl Nlp for Circle {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            let defect = x[0] * x[0] + x[1] * x[1] - 1.;
            rows[0] = self.scale * defect;
            -self.direction[0] * x[0] - self.direction[1] * x[1] + self.cost * defect
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
            for i in 0..2 {
                grad[i] = 2. * self.cost * x[i] - self.direction[i];
                jac.push((0, i, 2. * self.scale * x[i]));
            }
        }
    }

    // The added objective term vanishes on the circle but penalizes
    // tangent steps away from it. Its derivative changes the multiplier.
    for (lower, cost) in [(f64::NEG_INFINITY, 0.), (0., 0.), (0., 100.)] {
        let rows = Bounds::new(vec![lower], vec![0.]).unwrap();

        for i in 1..=100 {
            let theta = f64::from(i) * 2.39;
            let start = theta + 1.6 * (f64::from(i) * 1.7).sin();
            let scale = 10f64.powi(i % 11 - 5);
            let direction = [theta.cos(), theta.sin()];
            let r = solve_nlp(
                &Circle {
                    direction,
                    scale,
                    cost,
                },
                &[start.cos(), start.sin()],
                &rows,
                &Bounds::free(2),
                SqpSettings {
                    tolerance: 1e-8,
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(
                r.status,
                SqpStatus::Converged,
                "case {i} scale {scale} cost {cost}: {r:?}"
            );
            assert!(r.kkt_residual <= 1e-8 && r.violation <= 1e-8);
            // Coordinate and price errors differ from the KKT residual.
            assert!(r.x.iter().zip(direction).all(|(x, t)| (x - t).abs() < 2e-8));
            assert!((r.y[0] * scale - (cost - 0.5)).abs() < 2e-8);
        }
    }
}

#[test]
fn an_upper_row_and_lower_box_can_both_be_active() {
    struct Cut;

    impl Nlp for Cut {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            rows[0] = x[0] + x[1];
            (x[0] - 4.).powi(2) + x[1] * x[1]
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
            grad.copy_from_slice(&[2. * (x[0] - 4.), 2. * x[1]]);
            jac.extend([(0, 0, 1.), (0, 1, 1.)]);
        }
    }

    let r = converged(
        &Cut,
        &[0., 2.],
        Bounds::new(vec![-1.], vec![2.]).unwrap(),
        Bounds::nonnegative(2),
    );
    assert!((r.x[0] - 2.).abs() < 1e-6 && r.x[1] < 1e-6);
    assert!((r.y[0] + 4.).abs() < 1e-6);
}

#[test]
fn cancellation_while_testing_curvature_preserves_the_accepted_point() {
    struct Cancel(Control);

    impl Nlp for Cancel {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            0.5 * x[0] * x[0]
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], _: &mut Jacobian) {
            if x[0] != 1. {
                self.0.cancel();
            }
            grad[0] = x[0];
        }
    }

    let control = Control::new();
    let settings = SqpSettings {
        control: Some(control.clone()),
        ..Default::default()
    };
    let r = solve_nlp(
        &Cancel(control),
        &[1.],
        &Bounds::free(0),
        &Bounds::free(1),
        settings,
    )
    .unwrap();
    assert_eq!((r.status, r.iterations), (SqpStatus::Interrupted, 0));
    assert_eq!(r.x, [1.]);
}

#[test]
fn sparse_budget_with_active_box_bounds_preserves_prices() {
    struct Budget;

    impl Nlp for Budget {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            rows[0] = x.iter().sum();
            x.as_chunks::<2>()
                .0
                .iter()
                .map(|&[a, b]| 0.5 * ((a + 2.).powi(2) + (b - 1.).powi(2)))
                .sum()
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
            for (i, g) in grad.iter_mut().enumerate() {
                *g = x[i] + if i % 2 == 0 { 2. } else { -1. };
                jac.push((0, i, 1.));
            }
        }
    }

    // Above the old u32 limit for a dense Hessian. Only half the
    // coordinates remain movable after the first projection.
    let n = 70_000;
    let r = converged(
        &Budget,
        &vec![1.; n],
        Bounds::equal_to(vec![n as f64]).unwrap(),
        Bounds::nonnegative(n),
    );
    assert!((r.y[0] - 1.).abs() < 1e-8);
    assert!(
        r.x.as_chunks::<2>()
            .0
            .iter()
            .all(|&[a, b]| a.abs() < 1e-8 && (b - 2.).abs() < 1e-8)
    );
}

#[test]
fn projected_search_handles_uneven_curvature_and_fixed_variables() {
    struct Weighted;

    impl Nlp for Weighted {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            x.iter()
                .enumerate()
                .map(|(i, v)| 0.5 * (i + 1) as f64 * (v - (i % 7) as f64).powi(2))
                .sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Jacobian) {
            for (i, v) in g.iter_mut().enumerate() {
                *v = (i + 1) as f64 * (x[i] - (i % 7) as f64);
            }
        }
    }

    let n = 1024;
    let mut upper = vec![4.; n];
    upper[1] = 0.;
    let r = converged(
        &Weighted,
        &vec![2.; n],
        Bounds::free(0),
        Bounds::new(vec![0.; n], upper).unwrap(),
    );
    assert_eq!(r.x[1], 0.);

    for (i, x) in r.x.iter().enumerate().skip(2) {
        assert!((x - (i % 7).min(4) as f64).abs() < 1e-6);
    }
}

#[test]
fn distant_rows_recover_the_same_solution_as_local_rows() {
    struct Coupling(usize);

    impl Nlp for Coupling {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            for (i, r) in rows.iter_mut().enumerate() {
                *r = x[i] - 0.5 * x[i ^ self.0].sin();
            }

            x.iter().map(|v| 0.5 * (v - 1.).powi(2)).sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], jac: &mut Jacobian) {
            for (i, v) in g.iter_mut().enumerate() {
                let j = i ^ self.0;
                *v = x[i] - 1.;
                jac.extend([(i, i, 1.), (i, j, -0.5 * x[j].cos())]);
            }
        }
    }

    let n = 256;
    let initial: Vec<_> = (0..n).map(|i| (i as f64).sin()).collect();

    // Exchange neighbors, then couple rows 64 positions apart.
    for offset in [1, 64] {
        let r = converged(
            &Coupling(offset),
            &initial,
            Bounds::equal_to(vec![0.; n]).unwrap(),
            Bounds::free(n),
        );
        assert!(r.x.iter().all(|v| v.abs() < 1e-6));
        assert!(r.y.iter().all(|y| (y + 2.).abs() < 2e-6));
    }
}

#[test]
fn inconsistent_sparse_rows_cannot_claim_convergence() {
    struct Conflict;

    impl Nlp for Conflict {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            r.fill(x[0]);
            0.
        }

        fn derivatives(&self, _: &[f64], g: &mut [f64], jac: &mut Jacobian) {
            g.fill(0.);
            jac.extend([(0, 0, 1.), (1, 0, 1.)]);
        }
    }

    let r = solve_nlp(
        &Conflict,
        &[0.; 130],
        &Bounds::equal_to(vec![0., 1.]).unwrap(),
        &Bounds::free(130),
        SqpSettings {
            iteration_limit: 2,
            time_limit: Some(Duration::from_secs(2)),
            ..Default::default()
        },
    )
    .unwrap();
    assert_ne!(r.status, SqpStatus::Converged);
    assert!(r.kkt_residual >= 0.5 && r.violation >= 0.5);
}

#[test]
fn sparse_projection_releases_inactive_rows_and_respects_their_signs() {
    struct Caps;

    impl Nlp for Caps {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            for (v, row) in x.iter().zip(r) {
                *row = v * v;
            }

            x.iter()
                .enumerate()
                .map(|(i, v)| (v - if i % 2 == 0 { 2. } else { 0.5 }).powi(2))
                .sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (i, v) in x.iter().enumerate() {
                g[i] = 2. * (v - if i % 2 == 0 { 2. } else { 0.5 });
                j.push((i, i, 2. * v));
            }
        }
    }

    let n = 512;
    let r = converged(
        &Caps,
        &vec![1.2; n],
        Bounds::new(vec![f64::NEG_INFINITY; n], vec![1.; n]).unwrap(),
        Bounds::nonnegative(n),
    );

    for (i, (v, y)) in r.x.iter().zip(r.y).enumerate() {
        let (want, price) = if i % 2 == 0 { (1., -1.) } else { (0.5, 0.) };
        assert!((v - want).abs() < 1e-6 && (y - price).abs() < 1e-6);
    }
}

#[test]
fn curvature_spanning_six_orders_of_magnitude_with_and_without_rows() {
    struct Weighted(bool);

    let n = 1024;

    fn weight(i: usize) -> f64 {
        2f64.powi(((i / 2) % 21) as i32)
    }

    impl Nlp for Weighted {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            for (p, r) in x.as_chunks::<2>().0.iter().zip(rows) {
                *r = p[0] + p[1];
            }

            x.iter()
                .enumerate()
                .map(|(i, t)| weight(i) * (0.5 * t * t + 0.25 * t.powi(4)))
                .sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (i, v) in g.iter_mut().enumerate() {
                *v = weight(i) * x[i] * (1. + x[i] * x[i]);

                if self.0 {
                    j.push((i / 2, i, 1.));
                }
            }
        }
    }

    for m in [0, n / 2] {
        let r = solve_nlp(
            &Weighted(m > 0),
            &[0.75, -0.75].repeat(n / 2),
            &Bounds::equal_to(vec![0.; m]).unwrap(),
            &Bounds::free(n),
            SqpSettings {
                tolerance: 1e-8,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, SqpStatus::Converged);
        assert!(r.kkt_residual <= 1e-8);
        assert!(r.x.iter().all(|v| v.abs() < 1e-8));
    }
}

#[test]
fn nearly_dependent_equalities_recover_the_unique_point() {
    struct Coupled;

    const DELTA: f64 = 1. / 16_777_216.;

    impl Nlp for Coupled {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            for (i, v) in x.as_chunks::<2>().0.iter().enumerate() {
                r[i] = v[0] + v[1];
                r[i + x.len() / 2] = v[0] + (1. + DELTA) * v[1];
            }

            x.iter().map(|v| 0.5 * (v - 1.).powi(2)).sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (i, v) in g.iter_mut().enumerate() {
                *v = x[i] - 1.;
                j.extend([
                    (i / 2, i, 1.),
                    (
                        i / 2 + x.len() / 2,
                        i,
                        if i % 2 == 0 { 1. } else { 1. + DELTA },
                    ),
                ]);
            }
        }
    }

    let n = 512;
    let x: Vec<_> = (0..n).map(|i| (i as f64).cos()).collect();
    let r = solve_nlp(
        &Coupled,
        &x,
        &Bounds::equal_to(vec![0.; n]).unwrap(),
        &Bounds::free(n),
        SqpSettings {
            tolerance: 1e-8,
            time_limit: Some(Duration::from_secs(2)),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r.status, SqpStatus::Converged);
    assert!(r.kkt_residual <= 1e-8);
    assert!(r.x.iter().all(|v| v.abs() < 1e-8));
}

#[test]
fn short_wolfe_trials_can_expand_on_coupled_valleys() {
    struct Valleys;

    impl Nlp for Valleys {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            x.as_chunks::<2>()
                .0
                .iter()
                .map(|p| Rosenbrock.values(p, &mut []))
                .sum()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (p, d) in x
                .as_chunks::<2>()
                .0
                .iter()
                .zip(g.as_chunks_mut::<2>().0.iter_mut())
            {
                Rosenbrock.derivatives(p, d, j);
            }
        }
    }

    let n = 256;

    for period in 1..=16 {
        let x: Vec<_> = (0..n / 2)
            .flat_map(|i| [-1.2 + 0.02 * (i % period) as f64, 1.])
            .collect();

        let r = solve_nlp(
            &Valleys,
            &x,
            &Bounds::free(0),
            &Bounds::free(n),
            SqpSettings {
                tolerance: 1e-9,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, SqpStatus::Converged);
        assert!(r.x.iter().all(|v| (v - 1.).abs() < 1e-8));
    }
}

#[test]
fn dense_nearly_parallel_rows_recover_both_point_and_prices() {
    struct Dense(usize);

    fn coefficient(i: usize, j: usize) -> f64 {
        let sign = |k: usize| {
            if (k & j).count_ones().is_multiple_of(2) {
                1.
            } else {
                -1.
            }
        };
        (sign(i & !1) + if i % 2 == 1 { 1e-5 * sign(i) } else { 0. }) / 16.
    }

    impl Nlp for Dense {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            for (i, v) in r.iter_mut().enumerate() {
                *v = x
                    .iter()
                    .enumerate()
                    .map(|(j, x)| coefficient(i, j) * x)
                    .sum();
            }

            r[1] + 0.5 * x.iter().map(|v| v * v).sum::<f64>()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (k, v) in g.iter_mut().enumerate() {
                *v = x[k] + coefficient(1, k);
                j.extend((0..self.0).map(|i| (i, k, coefficient(i, k))));
            }
        }
    }

    let x: Vec<_> = (0..256).map(|i| (i as f64).sin()).collect();

    for m in [64, 256] {
        let r = solve_nlp(
            &Dense(m),
            &x,
            &Bounds::equal_to(vec![0.; m]).unwrap(),
            &Bounds::free(256),
            SqpSettings {
                tolerance: 1e-9,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, SqpStatus::Converged);
        assert!(r.kkt_residual <= 1e-9 && r.x.iter().all(|v| v.abs() < 1e-9));
        assert!((r.y[1] - 1.).abs() < 1e-5);
    }
}

// A weighted cycle with a known constrained minimizer at the origin.
// Each of the four sums can be represented by one row or by bounds.
struct Cycle {
    rows: bool,
}

const PRICES: [f64; 4] = [1., -0.5, 0.25, 0.];

impl Nlp for Cycle {
    fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
        r.fill(0.);

        let mut f = 0.;

        for (i, &v) in x.iter().enumerate() {
            if !r.is_empty() {
                r[i % 4] += v;
            }

            let delta = v - x[(i + 1) % x.len()];
            f += 0.5 * v * v + PRICES[i % 4] * v + 0.5 * (1 + i % 23 * 53) as f64 * delta * delta;
        }
        f
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
        g.copy_from_slice(x);

        for (i, &v) in x.iter().enumerate() {
            let k = (i + 1) % x.len();
            let delta = (1 + i % 23 * 53) as f64 * (v - x[k]);
            g[i] += PRICES[i % 4] + delta;
            g[k] -= delta;

            if self.rows {
                j.push((i % 4, i, 1.));
            }
        }
    }
}

#[test]
fn strongly_coupled_active_rows_and_boxes() {
    let x: Vec<_> = (0..256).map(|i| (i as f64 * 1.73).cos()).collect();

    let bounds = |n| Bounds::new([0., -2., 0., -2.].repeat(n), [2., 0., 0., 2.].repeat(n)).unwrap();
    // Fix a subset of the coordinates on every row. The others
    // remain free to move as the row multipliers change.
    let limits: Vec<_> = (0..x.len())
        .map(|i| if i % 5 == 0 { 0. } else { 2. })
        .collect();
    let partial = Bounds::new(limits.iter().map(|v| -v).collect(), limits).unwrap();

    for (rows, vars) in [
        (Bounds::free(0), bounds(64)),
        (bounds(1), Bounds::free(x.len())),
        (bounds(1), partial),
    ] {
        let r = solve_nlp(
            &Cycle {
                rows: !rows.is_empty(),
            },
            &x,
            &rows,
            &vars,
            SqpSettings {
                tolerance: 1e-8,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            r.status,
            SqpStatus::Converged,
            "residual={}",
            r.kkt_residual
        );
        assert!(r.kkt_residual <= 1e-8 && r.x.iter().all(|v| v.abs() < 1e-8));

        if !rows.is_empty() {
            assert!(r.y.iter().zip(PRICES).all(|(y, p)| (y - p).abs() < 1e-8));
        }
    }
}

#[test]
fn abandoned_curvature_probes_leave_the_accepted_point_intact() {
    struct Probe {
        control: Control,
        cancel: bool,
        fired: std::cell::Cell<bool>,
    }

    impl Nlp for Probe {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            assert!(!self.control.is_cancelled());
            if self.control.progress().iterations == 5 && !self.fired.replace(true) {
                if self.cancel {
                    self.control.cancel();
                }
                return f64::NAN;
            }

            Cycle { rows: true }.values(x, r)
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            assert!(!self.control.is_cancelled());
            Cycle { rows: true }.derivatives(x, g, j);
        }
    }

    let x: Vec<_> = (0..256).map(|i| (i as f64 * 1.73).cos()).collect();
    let rows = Bounds::equal_to(vec![0.; 4]).unwrap();
    let vars = Bounds::free(x.len());
    let last = solve_nlp(
        &Cycle { rows: true },
        &x,
        &rows,
        &vars,
        SqpSettings {
            iteration_limit: 5,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(last.status, SqpStatus::IterationLimit);

    for cancel in [true, false] {
        let probe = Probe {
            control: Control::new(),
            cancel,
            fired: false.into(),
        };
        let r = solve_nlp(
            &probe,
            &x,
            &rows,
            &vars,
            SqpSettings {
                control: Some(probe.control.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(probe.fired.get());

        if cancel {
            assert_eq!(r.status, SqpStatus::Interrupted);
            assert_eq!(r.x, last.x);
            assert_eq!(r.y, last.y);
            assert_eq!(r.objective, last.objective);
        } else {
            assert_eq!(r.status, SqpStatus::Converged);
            assert!(r.kkt_residual <= 1e-6);
        }
    }
}

#[test]
fn irrelevant_coordinates_and_objective_constants_do_not_swamp_real_steps() {
    struct Bowl {
        scale: f64,
        offset: f64,
    }

    impl Nlp for Bowl {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            self.offset + 0.5 * self.scale * x[1..].iter().map(|t| t * t).sum::<f64>()
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Jacobian) {
            g[0] = 0.;

            for (g, x) in g[1..].iter_mut().zip(&x[1..]) {
                *g = self.scale * x;
            }
        }
    }

    for (fixed, scale, offset, floor) in [
        (0., 1e20, 0., f64::NEG_INFINITY),
        (1e13, 3., 0., f64::NEG_INFINITY),
        (0., 3., 1e20, f64::NEG_INFINITY),
        (1e13, 3., -1e20, f64::NEG_INFINITY),
        (0., 3., 1e20, 0.1),
        (0., 3., -1e20, -0.5),
    ] {
        let n = 256;
        let mut lower = vec![floor; n];

        let mut upper = vec![f64::INFINITY; n];
        lower[0] = fixed;
        upper[0] = fixed;
        let r = solve_nlp(
            &Bowl { scale, offset },
            &vec![0.5; n],
            &Bounds::free(0),
            &Bounds::new(lower, upper).unwrap(),
            SqpSettings {
                tolerance: 1e-8,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            r.status,
            SqpStatus::Converged,
            "fixed={fixed}, scale={scale}, offset={offset}"
        );
        assert_eq!(r.x[0], fixed);
        assert!(r.x[1..].iter().all(|v| (v - floor.max(0.)).abs() <= 1e-8));
        assert!(r.kkt_residual <= 1e-8);
    }
}

#[test]
fn quartic_overshoot_preserves_the_bisection_bracket() {
    struct Quartic;

    impl Nlp for Quartic {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            256. * (0.25 * x[0].powi(4) + 0.5 * x[0].powi(2))
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Jacobian) {
            g[0] = 256. * (x[0].powi(3) + x[0]);
        }
    }

    // The initial slope gives a direction of -512. Bisection reaches
    // the minimizer at alpha = 1/512 within the first line search.
    let result = solve_nlp(
        &Quartic,
        &[1.],
        &Bounds::free(0),
        &Bounds::free(1),
        SqpSettings {
            iteration_limit: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(result.status, SqpStatus::Converged);
    assert!(result.kkt_residual <= 1e-6);
}

#[test]
fn rounded_objective_alone_cannot_validate_a_step() {
    struct Linear;

    impl Nlp for Linear {
        fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
            1e100 + x[0]
        }

        fn derivatives(&self, _: &[f64], g: &mut [f64], _: &mut Jacobian) {
            g[0] = 1.;
        }
    }

    let r = solve_nlp(
        &Linear,
        &[0.],
        &Bounds::free(0),
        &Bounds::free(1),
        SqpSettings::default(),
    )
    .unwrap();
    assert_eq!(r.status, SqpStatus::LineSearchFailed);
    assert_eq!(r.x, [0.]);
    assert_eq!(r.kkt_residual, 1.);
}

#[test]
fn many_overlapping_equalities_preserve_prices_even_with_a_cost_shift() {
    struct Triples(f64);

    impl Nlp for Triples {
        fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
            for (i, t) in r.iter_mut().enumerate() {
                *t = x[2 * i] + x[2 * i + 1] + 0.5 * x[2 * i + 2];
            }

            let cost = x
                .iter()
                .enumerate()
                .map(|(i, &t)| (1. + (i * 101 % 4093) as f64) * t * t * (0.5 + 0.125 * t * t))
                .sum::<f64>();
            self.0 + (cost + r.iter().sum::<f64>())
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Jacobian) {
            for (i, &v) in x.iter().enumerate() {
                g[i] = (1. + (i * 101 % 4093) as f64) * v * (1. + 0.5 * v * v);
            }
            for i in 0..x.len() / 2 {
                for (k, a) in [(0, 1.), (1, 1.), (2, 0.5)] {
                    g[2 * i + k] += a;
                    j.push((i, 2 * i + k, a));
                }
            }
        }
    }

    let n = 1025;
    let x: Vec<_> = (0..n)
        .map(|i| 0.5 * (i as f64 * 2.35 + 0.4).cos())
        .collect();

    for shift in [0., 1e20] {
        let r = solve_nlp(
            &Triples(shift),
            &x,
            &Bounds::equal_to(vec![0.; n / 2]).unwrap(),
            &Bounds::free(n),
            SqpSettings {
                tolerance: 1e-8,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, SqpStatus::Converged);
        assert!(r.x.iter().all(|v| v.abs() < 1e-8));
        assert!(r.y.iter().all(|v| (v - 1.).abs() < 1e-8));
        assert!(r.kkt_residual <= 1e-8);
    }
}

mod funnel {
    use super::*;
    use jkopt::{SqpGlobalization::Funnel, solve_nlp_with_globalization};

    struct Clearance;

    impl Nlp for Clearance {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            rows[0] = x[0] * x[0];
            100. * x[0]
        }

        fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
            grad[0] = 100.;
            jac.push((0, 0, 2. * x[0]));
        }
    }

    fn solve_clearance(
        nlp: &dyn Nlp,
        start: f64,
        lower: f64,
        settings: SqpSettings,
    ) -> SqpSolution {
        solve_nlp_with_globalization(
            nlp,
            &[start],
            &Bounds::at_least(vec![lower]).unwrap(),
            &Bounds::new(vec![0.], vec![2.]).unwrap(),
            settings,
            Funnel,
        )
        .unwrap()
    }

    #[test]
    fn restoration_recovers_the_original_price_on_a_curved_boundary() {
        // At x = 1/4 the affine constraint requires x >= 2.125 outside the box.
        // The large linear cost draws a penalized slack step towards zero.
        for start in [0.25, 0.01] {
            let r = solve_clearance(&Clearance, start, 1., SqpSettings::default());
            assert_eq!(r.status, SqpStatus::Converged, "{r:?}");
            assert!(r.kkt_residual <= 1e-6 && (r.x[0] - 1.).abs() <= 1e-6);
            // Stationarity at the minimum gives 100 = 2 x y.
            assert!((r.y[0] - 50.).abs() <= 1e-5, "{r:?}");
        }
    }

    #[test]
    fn restoration_charges_accepted_steps_and_keeps_slack_prices_private() {
        let control = Control::new();
        let settings = SqpSettings {
            control: Some(control.clone()),
            iteration_limit: 1,
            ..SqpSettings::default()
        };
        let r = solve_clearance(&Clearance, 0.25, 1., settings);
        assert_eq!((r.status, r.iterations), (SqpStatus::IterationLimit, 1));
        assert_eq!(control.progress().iterations, 1);
        assert!(r.objective > 25. && r.violation < 15. / 16., "{r:?}");
        assert_eq!(r.y, [0.]);
    }

    #[test]
    fn rejected_restoration_trials_preserve_the_accepted_point() {
        struct Domain(Option<Control>);

        impl Nlp for Domain {
            fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
                if x[0] > 0.25 {
                    if let Some(control) = &self.0 {
                        control.cancel();
                    } else {
                        return f64::NAN;
                    }
                }
                Clearance.values(x, rows)
            }

            fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
                Clearance.derivatives(x, grad, jac);
            }
        }

        for status in [
            SqpStatus::TimeLimit,
            SqpStatus::Interrupted,
            SqpStatus::LineSearchFailed,
        ] {
            let control = (status == SqpStatus::Interrupted).then(Control::new);
            let settings = SqpSettings {
                control: control.clone(),
                time_limit: (status == SqpStatus::TimeLimit).then_some(Duration::ZERO),
                ..SqpSettings::default()
            };
            let r = solve_clearance(&Domain(control), 0.25, 1., settings);
            assert_eq!((r.status, r.iterations), (status, 0), "{r:?}");
            assert_eq!(r.x, [0.25]);
            assert_eq!(r.y, [0.]);
            assert_eq!((r.objective, r.violation), (25., 15. / 16.));
        }
    }

    #[test]
    fn stationary_violation_cannot_pass_the_original_kkt_check() {
        // The first row has zero derivative at the seed but a feasible solution.
        // The second is impossible anywhere in the box.
        for (start, lower) in [(0., 1.), (2., 5.)] {
            let r = solve_clearance(&Clearance, start, lower, SqpSettings::default());
            assert_ne!(r.status, SqpStatus::Converged, "{r:?}");
            assert_eq!(r.iterations, 0, "{r:?}");
            assert_eq!(r.x, [start]);
            assert_eq!(r.violation, 1.);
            assert!(r.kkt_residual >= r.violation);
        }
    }

    #[test]
    fn pendulum_replays_from_an_infeasible_seed() {
        let vars = Bounds::new([-3., -1.].repeat(HORIZON), [3., 1.].repeat(HORIZON)).unwrap();
        let rows = Bounds::equal_to(vec![0.; HORIZON]).unwrap();
        let initial = [0.; 2 * HORIZON];
        let r = solve_nlp_with_globalization(
            &Pendulum,
            &initial,
            &rows,
            &vars,
            SqpSettings::default(),
            Funnel,
        )
        .unwrap();
        assert_eq!(r.status, SqpStatus::Converged, "{r:?}");
        assert!(r.kkt_residual <= 1e-6);
        let (mut angle, mut velocity) = (INITIAL, 0.);

        for &[next, torque] in r.x.as_chunks::<2>().0 {
            assert!(torque.abs() <= 1.);
            velocity += DT * (torque - angle.sin());
            angle += DT * velocity;
            assert!((next - angle).abs() < 1e-5, "{r:?}");
        }

        let reference = converged(&Pendulum, &initial, rows, vars);
        assert!((r.objective - reference.objective).abs() < 1e-5);
    }

    #[test]
    fn trust_region_recovers_when_the_initial_box_excludes_every_feasible_control() {
        use jkopt::Device;
        use jkopt::trajectory::{Dual, Method, Model, Shooting, Terms, Trajectory};

        struct Integrator;

        impl Model for Integrator {
            fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
                next[0] = x[0] + u[0];
            }

            fn terminal(&self, x: &[Dual], terms: &mut Terms) {
                terms.bound("minimum", x[0], 2.5, f64::INFINITY);
                terms.cost(100. * x[0]);
            }
        }

        let problem = Trajectory {
            model: &Integrator,
            initial: &[0.],
            controls: &Bounds::new(vec![0.], vec![4.]).unwrap(),
            scenarios: 0,
            shooting: Shooting::Single,
        };
        let result = problem
            .solve_with_globalization(
                &[0.],
                Method::Scp(Device::Cpu),
                SqpSettings::default(),
                Funnel,
            )
            .unwrap();
        assert_eq!(result.report.status, SqpStatus::Converged, "{result:?}");
        assert!(result.report.kkt_residual <= 1e-6 && result.report.violation <= 1e-6);
        assert!((result.controls[0] - 2.5).abs() <= 1e-6, "{result:?}");
        assert_eq!(result.states[0], result.controls);
    }

    #[test]
    fn cancelled_objective_steps_keep_the_last_accepted_prices() {
        struct Stop(Control);

        impl Nlp for Stop {
            fn values(&self, x: &[f64], g: &mut [f64]) -> f64 {
                if x[0] > 0. {
                    self.0.cancel();
                }
                g[0] = x[0];
                x[0]
            }

            fn derivatives(&self, _: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
                grad[0] = 1.;
                jac.push((0, 0, 1.));
            }
        }

        let control = Control::new();
        let r = solve_clearance(
            &Stop(control.clone()),
            0.,
            1.,
            SqpSettings {
                control: Some(control),
                ..SqpSettings::default()
            },
        );
        assert_eq!(r.status, SqpStatus::Interrupted);
        assert_eq!(r.iterations, 0);
        assert_eq!(r.x, [0.]);
        assert_eq!(r.y, [0.]);
        assert_eq!(r.kkt_residual, 1.);
    }

    #[test]
    fn repeated_line_search_failure_must_make_restoration_progress() {
        use std::cell::Cell;

        struct Domain(Control, Cell<usize>);

        impl Nlp for Domain {
            fn values(&self, x: &[f64], g: &mut [f64]) -> f64 {
                let attempts = self.1.get() + 1;
                self.1.set(attempts);

                if attempts > 120 {
                    self.0.cancel();
                }

                g[0] = x[1];

                if x[0] < 0. { f64::NAN } else { x[0] }
            }

            fn derivatives(&self, _: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
                grad.copy_from_slice(&[1., 0.]);
                jac.push((0, 1, 1.));
            }
        }

        let control = Control::new();
        let start = [0., f64::from_bits(2)];
        let r = solve_nlp_with_globalization(
            &Domain(control.clone(), Cell::new(0)),
            &start,
            &Bounds::equal_to(vec![0.]).unwrap(),
            &Bounds::free(2),
            SqpSettings {
                control: Some(control),
                tolerance: f64::from_bits(1),
                ..SqpSettings::default()
            },
            Funnel,
        )
        .unwrap();
        assert_ne!(r.status, SqpStatus::Interrupted);
        assert_ne!(r.status, SqpStatus::Converged);
        // A solver retaining subnormals can restore the equality exactly.
        assert!(r.iterations <= 1);
        assert_eq!(r.x[0], 0.);

        if r.iterations == 0 {
            assert_eq!(r.x, start);
        } else {
            assert!(r.violation < start[1]);
        }
    }

    #[test]
    fn two_rows_share_one_width_and_objective_failure_requires_backtracking() {
        struct Curves(f64, f64);

        impl Nlp for Curves {
            fn values(&self, x: &[f64], g: &mut [f64]) -> f64 {
                g.fill(self.0 * x[0].powi(2));
                self.1 * x[0].powi(2) - x[0]
            }

            fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
                grad[0] = 2. * self.1 * x[0] - 1.;

                for i in 0..2 {
                    jac.push((i, 0, 2. * self.0 * x[0]));
                }
            }
        }

        for (case, expected) in [(Curves(80., 0.), 0.5), (Curves(0., 2.), 0.25)] {
            let r = solve_nlp_with_globalization(
                &case,
                &[0.],
                &Bounds::at_most(vec![1.; 2]).unwrap(),
                &Bounds::free(1),
                SqpSettings {
                    iteration_limit: 1,
                    ..SqpSettings::default()
                },
                Funnel,
            )
            .unwrap();
            assert_eq!(r.x, [expected]);
        }
    }
}
