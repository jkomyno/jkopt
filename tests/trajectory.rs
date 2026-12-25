//! Exercise the public trajectory transcription with a non-flight plant.

use jkopt::trajectory::{Dual, Method, Model, Shooting, Terms, Trajectory};
use jkopt::{Bounds, Device, SqpSettings, SqpStatus};
use std::num::NonZeroUsize;

struct Cart;

impl Model for Cart {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[0] = x[0] + x[1] + u[0] * 0.5;
        next[1] = x[1] + u[0];
    }

    fn stage(&self, _: usize, _: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        terms.cost(u[0].square() * 0.5);
        terms.bound("speed", next[1], -2., 2.);
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.cost((x[0] - 1.).square() * 0.5);
    }
}

#[test]
fn both_methods_and_transcriptions_match_the_condensed_solution() {
    let bounds = Bounds::new(vec![-1.], vec![1.]).unwrap();

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        for shooting in [
            Shooting::Single,
            Shooting::Multiple(NonZeroUsize::new(1).unwrap()),
        ] {
            let problem = Trajectory {
                model: &Cart,
                initial: &[0., 0.],
                controls: &bounds,
                scenarios: 0,
                shooting,
            };
            let result = problem
                .solve(&[0., 0.], method, SqpSettings::default())
                .unwrap();
            assert_eq!(
                result.report.status,
                SqpStatus::Converged,
                "{method:?} {shooting:?} {result:?}"
            );

            // The final position is [1.5, 0.5] u. The Hessian is I + a a^T.
            for (u, expected) in result.controls.iter().zip([3. / 7., 1. / 7.]) {
                assert!((u - expected).abs() < 2e-6, "{result:?}");
            }

            assert!((result.states[1][0] - 5. / 7.).abs() < 3e-6);
            assert!(result.report.violation <= 1e-6);
        }
    }
}

#[test]
fn diagnostics_replay_the_projected_seed_and_locate_the_violation() {
    let bounds = Bounds::new(vec![-1.], vec![1.]).unwrap();
    let problem = Trajectory {
        model: &Cart,
        initial: &[0., 0.],
        controls: &bounds,
        scenarios: 0,
        shooting: Shooting::Multiple(NonZeroUsize::new(2).unwrap()),
    };

    let seed = [9., 1., 1., -0.25];

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        let settings = SqpSettings {
            iteration_limit: 0,
            ..SqpSettings::default()
        };
        let result = problem.solve(&seed, method, settings).unwrap();
        assert_eq!(result.report.status, SqpStatus::IterationLimit);
        assert_eq!(result.states[2], [4.5, 3.]);
        assert_eq!(result.shifted_controls(), [1., 1., -0.25, -0.25]);
        let bad = result.report.worst_row.unwrap();
        assert_eq!((bad.name.as_ref(), bad.stage, bad.amount), ("speed", 2, 1.));
        let control = jkopt::Control::new();
        control.cancel();
        let settings = SqpSettings {
            control: Some(control),
            ..SqpSettings::default()
        };
        assert_eq!(
            problem
                .solve(&seed, method, settings)
                .unwrap()
                .report
                .status,
            SqpStatus::Interrupted
        );
        let settings = SqpSettings {
            time_limit: Some(std::time::Duration::ZERO),
            ..SqpSettings::default()
        };
        assert_eq!(
            problem
                .solve(&seed, method, settings)
                .unwrap()
                .report
                .status,
            SqpStatus::TimeLimit
        );
    }
}

struct Paths;

impl Model for Paths {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[0] = x[0] + u[0];
    }

    fn stage(&self, _: usize, x: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        terms.bound("budget", x[0] + u[0].square(), -1., 2.);
        terms.loss(0, next[0] - 3.);
        terms.loss(1, -next[0] - 2.);
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.loss(1, x[0] * 0.5);
    }
}

#[test]
fn loss_is_maximized_after_aggregation_and_can_be_negative() {
    let bounds = Bounds::new(vec![-1.], vec![1.]).unwrap();
    let problem = Trajectory {
        model: &Paths,
        initial: &[0.],
        controls: &bounds,
        scenarios: 2,
        shooting: Shooting::Single,
    };

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        let solution = problem
            .solve(&[0.], method, SqpSettings::default())
            .unwrap();
        assert_eq!(solution.report.status, SqpStatus::Converged);
        assert_eq!(solution.report.active_scenarios, [0, 1]);
        assert!((solution.report.objective + 7. / 3.).abs() < 1e-6);
    }
}

#[test]
fn bad_dimensions_and_missing_scenarios_fail_cleanly() {
    let bounds = Bounds::free(2);
    let problem = Trajectory {
        model: &Paths,
        initial: &[0.],
        controls: &bounds,
        scenarios: 1,
        shooting: Shooting::Single,
    };

    for seed in [&[][..], &[1.], &[f64::NAN, 0.]] {
        assert_eq!(
            problem.solve(seed, Method::Sqp, SqpSettings::default()),
            Err(jkopt::SqpError::InvalidStart)
        );
    }

    assert_eq!(
        problem.solve(&[0., 0.], Method::Sqp, SqpSettings::default()),
        Err(jkopt::SqpError::NonFiniteEvaluation)
    );
}

struct Rendezvous {
    initial_target: f64,
    velocity: f64,
    at: usize,
}

impl Model for Rendezvous {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[0] = x[0] + u[0];
    }

    fn stage(&self, k: usize, _: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        terms.cost(u[0].square());

        if k + 1 == self.at {
            let target = self.initial_target + self.velocity * self.at as f64;
            terms.capture("intercept", &[next[0] - target], 0.2, 1e-4);
        }
    }
}

#[test]
fn capture_leads_the_target_at_the_declared_step_and_replays_the_margin() {
    for velocity in [0., 0.3] {
        let model = Rendezvous {
            initial_target: 1.,
            velocity,
            at: 2,
        };
        let problem = Trajectory {
            model: &model,
            initial: &[0.],
            controls: &Bounds::new(vec![-1.], vec![1.]).unwrap(),
            scenarios: 0,
            shooting: Shooting::Multiple(NonZeroUsize::new(1).unwrap()),
        };
        let result = problem
            .solve(&[0.; 3], Method::Sqp, SqpSettings::default())
            .unwrap();

        assert_eq!(result.report.status, SqpStatus::Converged, "{result:?}");
        let at_capture = result.controls[0] + result.controls[1];
        let miss = (1. + 2. * velocity - at_capture).abs();

        assert!(miss <= 0.2 && (miss * miss - 0.0399).abs() < 2e-6);
        assert!((result.states[1][0] - at_capture).abs() < 1e-12);
        assert!((result.controls[0] - result.controls[1]).abs() < 2e-5);
        assert!(result.controls[2].abs() < 1e-5);

        let stopped = problem
            .solve(
                &[0.; 3],
                Method::Sqp,
                SqpSettings {
                    iteration_limit: 0,
                    ..SqpSettings::default()
                },
            )
            .unwrap();
        assert_eq!(stopped.report.status, SqpStatus::IterationLimit);
        let row = stopped.report.worst_row.unwrap();

        assert_eq!((row.stage, row.name.as_ref()), (1, "intercept"));
        assert!((row.amount - ((1. + 2. * velocity).powi(2) - 0.0399)).abs() < 1e-12);
    }
}

struct Approach {
    pursuer: [f64; 2],
}

impl Model for Approach {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[0] = x[0] + u[0];
    }

    fn stage(&self, _: usize, x: &[Dual], _: &[Dual], next: &[Dual], terms: &mut Terms) {
        let [a, b] = self.pursuer;

        terms.cost((next[0] - 1.6).square());
        terms.miss_distance_chord("approach", &[x[0] - a], &[next[0] - b], 0.6, 1e-5);
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.miss_distance("other pursuer", &[x[0] + 1.], 0.4, 0.);
    }
}

#[test]
fn miss_distance_limits_approach_and_catches_a_crossing_between_clear_samples() {
    let problem = Trajectory {
        model: &Approach { pursuer: [2., 1.5] },
        initial: &[0.],
        controls: &Bounds::free(1),
        scenarios: 0,
        shooting: Shooting::Single,
    };
    let plan = problem
        .solve(&[0.], Method::Sqp, SqpSettings::default())
        .unwrap();

    assert_eq!(plan.report.status, SqpStatus::Converged, "{plan:?}");
    assert!((0.899..=0.9).contains(&plan.controls[0]));
    assert!(1.5 - plan.states[0][0] >= 0.6);

    let crossing = Trajectory {
        model: &Approach { pursuer: [-1., 1.] },
        ..problem
    };
    let stopped = crossing
        .solve(
            &[0.],
            Method::Sqp,
            SqpSettings {
                iteration_limit: 0,
                ..SqpSettings::default()
            },
        )
        .unwrap();
    let row = stopped.report.worst_row.unwrap();

    assert_eq!(stopped.report.status, SqpStatus::IterationLimit);
    assert_eq!((row.stage, row.row, row.name.as_ref()), (0, 1, "approach"));
    assert!((row.amount - 1.36001).abs() < 1e-12);
}

#[test]
fn guarded_distance_rows_preserve_feasible_seeds_and_reject_invalid_geometry() {
    struct Terminal(f64, f64);

    impl Model for Terminal {
        fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
            next[0] = x[0] + u[0];
        }

        fn terminal(&self, x: &[Dual], terms: &mut Terms) {
            terms.capture("arrival", x, self.0, self.1);
            terms.miss_distance("clearance", x, self.0, self.1);
        }
    }

    #[cfg(feature = "trajectory-check")]
    jkopt::trajectory::check_derivatives(
        &Trajectory {
            model: &Terminal(1., 0.1),
            initial: &[1.],
            controls: &Bounds::free(1),
            scenarios: 0,
            shooting: Shooting::Single,
        },
        &[0.2, -0.3, 0.1],
    );

    let solve = |model: Terminal| {
        Trajectory {
            model: &model,
            initial: &[1.],
            controls: &Bounds::free(1),
            scenarios: 0,
            shooting: Shooting::Single,
        }
        .solve(&[0.], Method::Sqp, SqpSettings::default())
    };

    let touching = solve(Terminal(1., 0.1)).unwrap();
    assert_eq!(touching.report.status, SqpStatus::Converged);
    assert_eq!(touching.report.violation, 0.);

    for model in [
        Terminal(-1., 0.),
        Terminal(1., -1.),
        Terminal(1e-250, 0.),
        Terminal(f64::MAX, 0.),
        Terminal(1., f64::NAN),
    ] {
        assert_eq!(solve(model), Err(jkopt::SqpError::NonFiniteEvaluation));
    }
}

#[cfg(feature = "trajectory-check")]
#[test]
fn cart_and_distance_derivatives_match_central_differences() {
    let check = |model: &dyn Model, initial: &[f64], scenarios, point: &[f64]| {
        jkopt::trajectory::check_derivatives(
            &Trajectory {
                model,
                initial,
                controls: &Bounds::free(1),
                scenarios,
                shooting: Shooting::Single,
            },
            point,
        );
    };

    let controls = [0.2, -0.35, 0.1, 0.4, -0.3];
    let rendezvous = Rendezvous {
        initial_target: 1.,
        velocity: 0.3,
        at: 2,
    };

    check(&Cart, &[0.4, -0.2], 0, &controls);
    check(&rendezvous, &[0.1], 0, &controls);
    check(&Approach { pursuer: [2., 1.5] }, &[0.3], 0, &controls);
    check(&Paths, &[0.1], 2, &[0.2, -0.35, 0.1, 0.4, -0.3, -2.]);
}

#[cfg(feature = "trajectory-check")]
#[test]
fn coupled_dynamics_carry_running_and_terminal_losses_to_controls_and_nodes() {
    struct Coupled(usize);

    impl Model for Coupled {
        fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
            next[0] = x[0] + x[1] * u[0];
            next[1] = x[1] + x[0] * u[1];
        }

        fn stage(&self, _: usize, x: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
            terms.cost(x[0] * u[1]);
            terms.bound("coupling", x[1] * next[0] + u[1], -1., 1.);

            for i in 0..self.0 {
                terms.loss(i, (next[i] - u[i]).square());
            }
        }

        fn terminal(&self, x: &[Dual], terms: &mut Terms) {
            terms.cost(x[1].square());
            terms.loss(0, x[0] * x[1]);
            terms.bound("sum", x[0] + x[1], 0., 0.);
        }
    }

    let point = [0.1, -0.2, 0.3, 0.4, -0.1, 0.5, 0.2, -0.3, 1.5];

    for scenarios in [1, 2] {
        let problem = Trajectory {
            model: &Coupled(scenarios),
            initial: &[0.3, -0.4],
            controls: &Bounds::free(2),
            scenarios,
            shooting: Shooting::Single,
        };

        let n = 8 + usize::from(scenarios > 1);
        jkopt::trajectory::check_derivatives(&problem, &point[..n]);
    }
}

#[cfg(feature = "trajectory-check")]
#[test]
fn both_derivative_paths_replay_the_same_controls_and_objectives() {
    use jkopt::trajectory::profile::{self, Path};

    for shooting in [
        Shooting::Single,
        Shooting::Multiple(NonZeroUsize::new(2).unwrap()),
    ] {
        for (model, initial, scenarios) in [
            (&Cart as &dyn Model, &[0., 0.][..], 0),
            (&Paths, &[0.][..], 2),
        ] {
            let problem = Trajectory {
                model,
                initial,
                controls: &Bounds::new(vec![-1.], vec![1.]).unwrap(),
                scenarios,
                shooting,
            };

            let run = |path| {
                let (plan, timings) = profile::measure(path, || {
                    problem
                        .solve(&[0.1; 4], Method::Sqp, SqpSettings::default())
                        .unwrap()
                });
                assert_eq!(plan.report.status, SqpStatus::Converged);
                assert!(plan.report.violation <= 1e-6);
                assert!(timings.evaluations > 0);

                plan
            };
            let f = run(Path::Forward);
            let s = run(Path::Structured);

            assert!((f.report.objective - s.report.objective).abs() <= 1e-6);
            assert!(
                f.controls
                    .iter()
                    .zip(s.controls)
                    .all(|(x, y)| (x - y).abs() <= 1e-6)
            );
        }
    }
}

#[derive(Clone, Copy)]
enum Cancellation {
    Gradient,
    StageTotal,
}

impl Model for Cancellation {
    fn dynamics(&self, k: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[0] = if k == 0 { u[0] } else { x[0] };
    }

    fn stage(&self, k: usize, _: &[Dual], _: &[Dual], next: &[Dual], terms: &mut Terms) {
        match (self, k) {
            (Self::Gradient, 0) => terms.cost(1e16 * next[0]),
            (Self::Gradient, 1) => terms.cost(-1e16 * next[0]),
            (Self::StageTotal, 0 | 2) => terms.cost(1e308.into()),
            (Self::StageTotal, 1) => {
                terms.cost((-1e308).into());
                terms.cost((-1e308).into());
            }
            _ => {}
        }
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.cost((x[0] - 0.5).square());
    }
}

fn check_cancellation(model: Cancellation) {
    let problem = Trajectory {
        model: &model,
        initial: &[0.],
        controls: &Bounds::free(1),
        scenarios: 0,
        shooting: Shooting::Single,
    };

    let run = || problem.solve(&[0.; 24], Method::Sqp, SqpSettings::default());
    let solution = run().unwrap();
    assert_eq!(solution.report.status, SqpStatus::Converged);
    assert!(
        (solution.controls[0] - 0.5).abs() < 1e-6,
        "{:?}",
        solution.report
    );
    assert!(solution.report.objective < 1e-12);

    #[cfg(feature = "trajectory-check")]
    {
        use jkopt::trajectory::profile::{self, Path};

        assert_eq!(profile::measure(Path::Forward, run).0.unwrap(), solution);
        let structured = profile::measure(Path::Structured, run).0;

        match model {
            Cancellation::Gradient => assert_eq!(structured.unwrap(), solution),
            Cancellation::StageTotal => {
                assert_eq!(structured, Err(jkopt::SqpError::NonFiniteEvaluation))
            }
        }
    }
}

#[test]
fn cancelling_stage_costs_preserve_the_terminal_gradient() {
    check_cancellation(Cancellation::Gradient);
}

#[test]
fn isolated_stage_totals_can_overflow_for_a_finite_rollout() {
    check_cancellation(Cancellation::StageTotal);
}

#[test]
fn scaled_dynamics_can_have_finite_forward_derivatives_when_adjoints_overflow() {
    struct Scaled;

    impl Model for Scaled {
        fn dynamics(&self, k: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
            let scale = 2_f64.powi(514);
            next[0] = match k {
                0 => u[0] / scale,
                1 => x[0] / scale,
                2 | 3 => x[0] * scale,
                _ => x[0],
            };
        }

        fn terminal(&self, x: &[Dual], terms: &mut Terms) {
            terms.cost((x[0] - 1.).square());
        }
    }

    let problem = Trajectory {
        model: &Scaled,
        initial: &[0.],
        controls: &Bounds::new(vec![-1.], vec![1.]).unwrap(),
        scenarios: 0,
        shooting: Shooting::Single,
    };

    let run = || problem.solve(&[0.; 24], Method::Sqp, SqpSettings::default());
    let solution = run().unwrap();

    assert_eq!(solution.report.status, SqpStatus::Converged);
    assert!((solution.controls[0] - 1.).abs() <= 1e-6);
    assert!(solution.report.objective.abs() <= 1e-12);

    #[cfg(feature = "trajectory-check")]
    {
        use jkopt::trajectory::profile::{self, Path};

        assert_eq!(profile::measure(Path::Forward, run).0.unwrap(), solution);
        assert_eq!(
            profile::measure(Path::Structured, run).0,
            Err(jkopt::SqpError::NonFiniteEvaluation)
        );
    }
}

#[test]
fn bounded_scp_charges_a_rejected_trial_and_checks_before_retrying() {
    use std::time::Duration;

    struct Steep;

    impl Model for Steep {
        fn dynamics(&self, _: usize, _: &[Dual], u: &[Dual], next: &mut [Dual]) {
            next[0] = u[0];
        }

        fn terminal(&self, x: &[Dual], terms: &mut Terms) {
            terms.cost(100. * (x[0] - 0.2).square());
        }
    }

    let problem = Trajectory {
        model: &Steep,
        initial: &[0.],
        controls: &Bounds::free(1),
        scenarios: 0,
        shooting: Shooting::Single,
    };

    let cap = SqpSettings {
        iteration_limit: 1,
        ..SqpSettings::default()
    };

    // The full first trial jumps from zero to one and increases the cost.
    let mut calls = Vec::new();
    let limited = problem
        .solve_bounded_scp(&[0.], Device::Cpu, cap.clone(), |i| {
            calls.push(i);
            Duration::MAX
        })
        .unwrap();
    assert_eq!(calls, [1]);
    assert_eq!(limited.report.status, SqpStatus::IterationLimit);
    assert_eq!(limited.report.iterations, 0);
    assert_eq!(limited.controls, [0.]);

    let ordinary = problem.solve(&[0.], Method::Scp(Device::Cpu), cap).unwrap();
    assert_eq!(ordinary.report.iterations, 1);
    assert!(ordinary.report.objective < limited.report.objective);

    let stopped = problem
        .solve_bounded_scp(&[0.], Device::Cpu, SqpSettings::default(), |i| {
            if i < 2 { Duration::MAX } else { Duration::ZERO }
        })
        .unwrap();
    assert_eq!(stopped.report.status, SqpStatus::TimeLimit);
    assert_eq!(stopped.report.iterations, 0);

    let solved = problem
        .solve_bounded_scp(
            &[0.2],
            Device::Cpu,
            SqpSettings {
                iteration_limit: 0,
                ..Default::default()
            },
            |_| panic!("already optimal"),
        )
        .unwrap();
    assert_eq!(solved.report.status, SqpStatus::Converged);
}
