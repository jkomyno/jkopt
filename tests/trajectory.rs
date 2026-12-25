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
