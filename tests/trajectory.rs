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
