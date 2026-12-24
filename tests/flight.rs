//! Check simulated flight through the public controller.

use jkopt::SqpSettings;
use jkopt::flight::{Controller, Disc, Error, Input, Link, Model, Scenario, State};

#[test]
fn measured_motion_matches_the_drag_and_turn_update() {
    let model = Model {
        dt: 0.5,
        drag: 0.25,
        ..Model::default()
    };

    let initial = State {
        position: [1., 2.],
        speed: 2.,
        heading: 0.,
    };
    let next = model.advance(
        initial,
        Input {
            thrust: 2.,
            turn_rate: 1.,
        },
    );
    assert_eq!(next.speed, 2.5);
    assert_eq!(next.heading, 0.5);
    assert_eq!(
        next.position,
        [1. + 1.25 * 0.5_f64.cos(), 2. + 1.25 * 0.5_f64.sin()]
    );
    let estimate = model.estimate(initial, next.position).unwrap();
    assert!((estimate.speed - next.speed).abs() < 1e-12);
    assert!((estimate.heading - next.heading).abs() < 1e-12);
    assert!(model.estimate(initial, [f64::NAN, 1.]).is_err());
}

fn at(x: f64, y: f64) -> State {
    State {
        position: [x, y],
        ..State::default()
    }
}

#[test]
fn shared_control_minimizes_the_worse_of_two_paths() {
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [
        Scenario {
            positions: vec![vec![[0., 0.]]],
        },
        Scenario {
            positions: vec![vec![[2., 0.]]],
        },
    ];
    let plan = mpc
        .step(&[at(0., 0.)], &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(
        (plan.steps[0].inputs[0].thrust - 1.).abs() < 1e-5,
        "{plan:?}"
    );
    assert!((plan.cost - 1.1).abs() < 1e-5);
}

#[test]
fn assignment_and_link_limit_change_the_plan() {
    let initial = [at(0., 0.), at(0., 2.)];
    let paths = [Scenario {
        positions: vec![vec![[2., 2.], [0., 0.]]],
    }];

    let link = Link {
        agents: [0, 1],
        range: 2.1,
    };
    let mut mpc = Controller::new(Model::default(), vec![link]).unwrap();
    let plan = mpc
        .step(&initial, &paths, &[], SqpSettings::default())
        .unwrap();
    assert_eq!(plan.roles, [1, 0]);
    let states = &plan.steps[0].states;
    let [x, y] = states[0].position;
    let [u, v] = states[1].position;
    assert!(((x - u).hypot(y - v) - 2.1).abs() < 1e-5, "{plan:?}");
    assert!(u > 1.);
}

#[test]
fn rejects_crossings_even_with_clear_endpoints() {
    let model = Model {
        max_thrust: 0.,
        max_turn: 0.,
        ..Model::default()
    };
    let mut mpc = Controller::new(model, vec![]).unwrap();
    let left = State {
        speed: 4.,
        ..at(-2., 0.)
    };

    let right = State {
        speed: 4.,
        heading: std::f64::consts::PI,
        ..at(2., 0.)
    };

    let paths = [Scenario {
        positions: vec![vec![[2., 0.], [-2., 0.]]],
    }];
    let result = mpc.step(&[left, right], &paths, &[], SqpSettings::default());
    assert!(
        matches!(result, Err(Error::Stopped(_) | Error::Unsafe)),
        "{result:?}"
    );
    let disc = Disc {
        center: [0., 0.],
        radius: 1.,
    };

    let paths = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    let result = mpc.step(&[left], &paths, &[disc], SqpSettings::default());
    assert!(
        matches!(result, Err(Error::Stopped(_) | Error::Unsafe)),
        "{result:?}"
    );
}

#[test]
fn feedback_replans_from_observations_and_invalidates_failed_starts() {
    use jkopt::{Control, SqpStatus};
    use std::time::Duration;

    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [Scenario {
        positions: vec![vec![[1., 0.]], vec![[2., 0.]]],
    }];

    let initial = [at(0., 0.)];
    let first = mpc
        .step(&initial, &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(!first.warm_started);
    let observed = [at(0.8, 0.)];
    let next = mpc
        .step(&observed, &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(next.warm_started);
    assert_eq!(
        next.steps[0].states[0],
        Model::default().advance(observed[0], next.steps[0].inputs[0])
    );
    assert!(next.steps[0].inputs[0].thrust < first.steps[0].inputs[0].thrust);

    let timeout = SqpSettings {
        time_limit: Some(Duration::ZERO),
        ..SqpSettings::default()
    };
    assert_eq!(
        mpc.step(&observed, &paths, &[], timeout),
        Err(Error::Stopped(SqpStatus::TimeLimit))
    );
    let cold = mpc
        .step(&initial, &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(!cold.warm_started);
    let control = Control::new();
    control.cancel();
    let cancelled = SqpSettings {
        control: Some(control),
        ..SqpSettings::default()
    };
    assert_eq!(
        mpc.step(&initial, &paths, &[], cancelled),
        Err(Error::Stopped(SqpStatus::Interrupted))
    );
    let limited = SqpSettings {
        iteration_limit: 0,
        ..SqpSettings::default()
    };
    assert_eq!(
        mpc.step(&initial, &paths, &[], limited),
        Err(Error::Stopped(SqpStatus::IterationLimit))
    );
}

#[test]
fn avoids_a_disc_by_limiting_thrust() {
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];

    let disc = Disc {
        center: [1.5, 0.],
        radius: 0.5,
    };
    let plan = mpc
        .step(&[at(0., 0.)], &paths, &[disc], SqpSettings::default())
        .unwrap();

    let x = plan.steps[0].states[0].position[0];
    assert!((0.999..=1.).contains(&x), "{plan:?}");
    assert_eq!(
        mpc.step(&[at(1.5, 0.)], &paths, &[disc], SqpSettings::default()),
        Err(Error::Unsafe)
    );
}

#[test]
fn rejects_malformed_inputs() {
    assert!(
        Controller::new(
            Model {
                dt: 0.,
                ..Model::default()
            },
            vec![]
        )
        .is_err()
    );
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let initial = [at(0., 0.)];

    for positions in [
        vec![],
        vec![vec![]],
        vec![vec![[0., 1.]], vec![]],
        vec![vec![[f64::INFINITY, 0.]]],
    ] {
        assert!(matches!(
            mpc.step(
                &initial,
                &[Scenario { positions }],
                &[],
                SqpSettings::default()
            ),
            Err(Error::Invalid(_))
        ));
    }

    let mut mpc = Controller::new(
        Model::default(),
        vec![Link {
            agents: [0, 1],
            range: 2.,
        }],
    )
    .unwrap();
    assert!(matches!(
        mpc.step(
            &initial,
            &[Scenario {
                positions: vec![vec![[1., 0.]]]
            }],
            &[],
            SqpSettings::default()
        ),
        Err(Error::Invalid(_))
    ));
}

#[test]
fn narrow_formation_keeps_a_feasible_stationary_plan() {
    let model = Model {
        max_thrust: 0.,
        ..Model::default()
    };

    let link = Link {
        agents: [0, 1],
        range: 1.0000001,
    };
    let mut mpc = Controller::new(model, vec![link]).unwrap();
    let states = [at(0., 0.), at(0., 1.00000005)];
    let paths = [Scenario {
        positions: vec![states.map(|s| s.position).to_vec()],
    }];
    let plan = mpc
        .step(
            &states,
            &paths,
            &[],
            SqpSettings {
                tolerance: 1e-8,
                ..SqpSettings::default()
            },
        )
        .unwrap();
    assert_eq!(plan.steps[0].states, states);
}

#[test]
fn active_speed_limit_survives_strict_replay() {
    let model = Model {
        max_speed: 0.75,
        ..Model::default()
    };
    let mut mpc = Controller::new(model, vec![]).unwrap();
    let paths = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    let plan = mpc
        .step(&[State::default()], &paths, &[], SqpSettings::default())
        .unwrap();
    assert!((0.749..=0.75).contains(&plan.steps[0].states[0].speed));
}

#[test]
fn turns_toward_a_lateral_role_from_rest() {
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [Scenario {
        positions: vec![vec![[0., 2.]]],
    }];

    let plan = mpc
        .step(&[State::default()], &paths, &[], SqpSettings::default())
        .unwrap();

    let input = plan.steps[0].inputs[0];
    assert!(input.thrust > 0. && input.turn_rate > 0., "{plan:?}");
    assert!(plan.cost < 4.);
}
