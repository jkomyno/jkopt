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
