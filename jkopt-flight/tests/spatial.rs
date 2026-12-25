//! Exercise the spatial controller through observations and applied commands.

use std::f64::consts::{FRAC_PI_2, PI};

use jkopt::{SqpSettings, flight};
use jkopt_flight::{Controller, Error, Input, Model, Scenario, Sphere, State};

#[test]
fn displacement_recovers_speed_pitch_and_wrapped_heading() {
    let model = Model {
        dt: 0.5,
        drag: 0.25,
        ..Model::default()
    };

    let initial = State {
        position: [1., -2., 3.],
        speed: 2.,
        heading: PI - 0.1,
        pitch: -0.1,
    };
    let next = model.advance(
        initial,
        Input {
            thrust: 2.,
            turn_rate: 0.4,
            pitch_rate: 0.6,
        },
    );
    let observed = model.estimate(initial, next.position).unwrap();

    assert!((observed.speed - 2.5).abs() < 1e-12);
    assert!((observed.pitch - 0.2).abs() < 1e-12);
    assert!((observed.heading + PI - 0.1).abs() < 1e-12);
    assert!((next.position[2] - 3. - 1.25 * 0.2_f64.sin()).abs() < 1e-12);
    assert!((observed.pitch - next.pitch).abs() < 1e-12);
    assert!((observed.heading - next.heading).cos() > 1. - 1e-12);

    let stopped = model.estimate(initial, initial.position).unwrap();
    assert_eq!(
        stopped,
        State {
            speed: 0.,
            ..initial
        }
    );
    assert!(model.estimate(initial, [1., -2., 4.]).is_err());
    assert!(model.estimate(initial, [1., -2., f64::NAN]).is_err());
}

#[test]
fn altitude_reverses_the_planar_assignment() {
    let planar = [0., 1.5].map(|x| flight::State {
        position: [x, 0.],
        ..flight::State::default()
    });

    let flat = flight::Scenario {
        positions: vec![vec![[0., 0.], [1.5, 0.]]],
    };

    let mut level = flight::Controller::new(flight::Model::default(), vec![]).unwrap();
    let plan = level
        .step(&planar, &[flat], &[], SqpSettings::default())
        .unwrap();
    assert_eq!(plan.roles, [0, 1]);

    let states = [
        State::default(),
        State {
            position: [1.5, 0., 4.],
            heading: PI,
            ..State::default()
        },
    ];

    let paths = [Scenario {
        positions: vec![vec![[0., 0., 4.], [1.5, 0., 0.]]],
    }];

    let mut fleet = Controller::new(Model::default(), vec![]).unwrap();
    let plan = fleet
        .step(&states, &paths, &[], SqpSettings::default())
        .unwrap();
    assert_eq!(plan.roles, [1, 0]);
}

#[test]
fn replay_rejects_crossing_chords_with_clear_endpoints() {
    let model = Model {
        max_thrust: 0.,
        max_turn: 0.,
        max_pitch_rate: 0.,
        ..Model::default()
    };
    let mut fleet = Controller::new(model, vec![]).unwrap();
    let uphill = State {
        position: [-2., 0., -1.],
        speed: 20_f64.sqrt(),
        heading: 0.,
        pitch: 0.5_f64.atan(),
    };
    let downhill = State {
        position: [2., 0., 1.],
        heading: PI,
        pitch: -uphill.pitch,
        ..uphill
    };

    let coast = Input::default();
    let hazard = Sphere {
        center: [0.; 3],
        radius: 0.5,
    };
    let below = Sphere {
        center: [0., 0., -1.],
        ..hazard
    };

    assert!(fleet.replay(&[uphill], &[coast], &[below]).is_ok());
    assert_eq!(
        fleet.replay(&[uphill], &[coast], &[hazard]),
        Err(Error::Unsafe)
    );
    assert_eq!(
        fleet.replay(&[uphill, downhill], &[coast; 2], &[]),
        Err(Error::Unsafe)
    );

    let paths = [Scenario {
        positions: vec![vec![downhill.position]],
    }];
    let result = fleet.step(&[uphill], &paths, &[hazard], SqpSettings::default());
    assert!(
        matches!(result, Err(Error::Stopped(_) | Error::Unsafe)),
        "{result:?}"
    );
}

#[test]
fn replay_rejects_negative_speed_after_a_coarse_drag_step() {
    let model = Model {
        dt: 2.,
        drag: 0.5,
        ..Model::default()
    };

    let initial = State {
        speed: 2.,
        ..State::default()
    };

    let coast = Input::default();
    let fleet = Controller::new(model, vec![]).unwrap();

    assert_eq!(model.advance(initial, coast).speed, -2.);
    assert_eq!(fleet.replay(&[initial], &[coast], &[]), Err(Error::Unsafe));
}

#[test]
fn climbing_minimax_command_splits_two_forecasts() {
    let state = State {
        pitch: 0.75_f64.atan(),
        ..State::default()
    };

    let paths = [[0.; 3], [1.6, 0., 1.2]].map(|target| Scenario {
        positions: vec![vec![target]],
    });

    let mut fleet = Controller::new(Model::default(), vec![]).unwrap();
    let plan = fleet
        .step(&[state], &paths, &[], SqpSettings::default())
        .unwrap();

    let next = plan.steps[0].states[0];

    assert!((next.position[0] - 0.8).abs() < 1e-5, "{plan:?}");
    assert!((next.position[2] - 0.6).abs() < 1e-5, "{plan:?}");
    assert!((plan.cost - 1.1).abs() < 1e-5, "{plan:?}");
}

#[test]
fn idle_agent_turns_and_climbs_toward_a_lateral_role() {
    let mut fleet = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [Scenario {
        positions: vec![vec![[0., 1., 1.]]],
    }];
    let plan = fleet
        .step(&[State::default()], &paths, &[], SqpSettings::default())
        .unwrap();
    let [_, y, z] = plan.steps[0].states[0].position;

    assert!(y > 0. && z > 0. && plan.cost < 2., "{plan:?}");
}

#[test]
fn replanning_shifts_three_commands_and_invalidates_the_seed_on_error() {
    let model = Model::default();
    let mut fleet = Controller::new(model, vec![]).unwrap();
    let mut observed = State {
        speed: 0.5,
        ..State::default()
    };

    for tick in 0..3 {
        let paths = [Scenario {
            positions: (1..=2)
                .map(|k| {
                    let t = f64::from(tick + k);
                    vec![[t, 0.1 * t, 0.2 * t]]
                })
                .collect(),
        }];
        let plan = fleet
            .step(&[observed], &paths, &[], SqpSettings::default())
            .unwrap();

        let last = plan.steps[1].inputs[0];
        let shifted = [last.thrust, last.turn_rate, last.pitch_rate].repeat(2);

        assert_eq!(plan.warm_started, tick > 0);
        assert_eq!(fleet.warm_start(), Some(shifted.as_slice()));

        let next = model.advance(observed, plan.steps[0].inputs[0]);
        assert_eq!(next, plan.steps[0].states[0]);
        observed = model.estimate(observed, next.position).unwrap();
    }

    let invalid = Scenario {
        positions: vec![vec![[0., 0., f64::INFINITY]]],
    };
    assert!(matches!(
        fleet.step(&[observed], &[invalid], &[], SqpSettings::default()),
        Err(Error::Invalid(_))
    ));
    assert!(fleet.warm_start().is_none());
    assert!(fleet.last_report().is_none());
}

#[test]
fn pitch_envelope_excludes_the_vertical_singularity() {
    let model = Model {
        max_pitch: FRAC_PI_2,
        ..Model::default()
    };
    assert!(matches!(
        Controller::new(model, vec![]),
        Err(Error::Invalid(_))
    ));
}

#[test]
fn replay_checks_commands_links_and_shape_before_flight() {
    use jkopt_flight::Link;

    let link = Link {
        agents: [0, 1],
        range: 2.1,
    };

    let states = [0., 2.].map(|z| State {
        position: [0., 0., z],
        ..State::default()
    });

    let fleet = Controller::new(Model::default(), vec![link]).unwrap();
    let mut inputs = [Input::default(); 2];
    let still = fleet.replay(&states, &inputs, &[]).unwrap();

    assert_eq!(still, states);
    assert!(matches!(
        fleet.replay(&states, &inputs[..1], &[]),
        Err(Error::Invalid(_))
    ));
    assert!(matches!(
        fleet.replay(&states[..1], &inputs[..1], &[]),
        Err(Error::Invalid(_))
    ));
    inputs[1].thrust = 1.;
    inputs[1].pitch_rate = 0.5;
    assert_eq!(fleet.replay(&states, &inputs, &[]), Err(Error::Unsafe));
    inputs[1].pitch_rate = f64::NAN;
    assert_eq!(fleet.replay(&states, &inputs, &[]), Err(Error::Unsafe));
}

#[test]
fn stopped_updates_drop_controls_and_report_original_forecast_labels() {
    use jkopt::SqpStatus;

    let mut fleet = Controller::new(Model::default(), vec![]).unwrap();
    let paths = [0., 2., 0.].map(|x| Scenario {
        positions: vec![vec![[x, 0., 0.]]],
    });

    let states = [State::default()];
    fleet
        .step(&states, &paths, &[], SqpSettings::default())
        .unwrap();
    assert_eq!(fleet.last_report().unwrap().active_scenarios, [0, 1, 2]);
    assert!((fleet.warm_start().unwrap()[0] - 1.).abs() < 1e-5);
    let limited = SqpSettings {
        iteration_limit: 0,
        ..SqpSettings::default()
    };

    let changed = [State {
        speed: 0.25,
        ..State::default()
    }];
    assert_eq!(
        fleet.step(&changed, &paths, &[], limited),
        Err(Error::Stopped(SqpStatus::IterationLimit))
    );
    assert!(fleet.warm_start().is_none());
    assert_eq!(fleet.last_report().unwrap().active_scenarios, [0, 2]);
}

#[test]
fn short_chord_through_a_small_sphere_is_still_a_crossing() {
    let fleet = Controller::new(Model::default(), vec![]).unwrap();
    let state = State {
        position: [-1e-200, 0., 0.],
        speed: 2e-200,
        ..State::default()
    };

    let hazard = Sphere {
        center: [0.; 3],
        radius: 5e-201,
    };

    assert_eq!(
        fleet.replay(&[state], &[Input::default()], &[hazard]),
        Err(Error::Unsafe)
    );
}

#[test]
fn estimating_motion_at_the_limit_allows_the_next_tick() -> Result<(), Error> {
    let model = Model {
        dt: 0.1,
        max_speed: 3.,
        ..Model::default()
    };
    let controller = Controller::new(model, vec![])?;

    for (heading, pitch) in [(0., 0.), (0.7, model.max_pitch), (-0.2, -model.max_pitch)] {
        let mut state = State {
            speed: 3.,
            heading,
            pitch,
            ..State::default()
        };

        for _ in 0..50 {
            let next = controller.replay(&[state], &[Input::default()], &[])?[0];
            state = model.estimate(state, next.position)?;
            assert!(
                (state.speed - 3.).abs() < 1e-11 && state.speed <= 3.,
                "{state:?}"
            );
            assert!(
                (state.pitch - pitch).abs() < 1e-11 && state.pitch.abs() <= model.max_pitch,
                "{state:?}"
            );
        }
    }

    let fast = model.estimate(State::default(), [0.3001, 0., 0.])?;
    assert!(fast.speed > model.max_speed);
    assert_eq!(
        controller.replay(&[fast], &[Input::default()], &[]),
        Err(Error::Invalid("state"))
    );
    let steep = model.estimate(State::default(), [0.01, 0., 0.1])?;
    assert!(steep.pitch > model.max_pitch);
    assert_eq!(
        controller.replay(&[steep], &[Input::default()], &[]),
        Err(Error::Invalid("state"))
    );
    Ok(())
}

#[test]
fn the_maximum_speed_measurement_keeps_the_shifted_plan_usable() -> Result<(), Error> {
    let model = Model {
        dt: 0.1,
        max_speed: 3.,
        max_thrust: 0.,
        max_turn: 0.,
        max_pitch_rate: 0.,
        ..Model::default()
    };
    let mut fleet = Controller::new(model, vec![])?;
    let mut state = State {
        speed: 3.,
        ..State::default()
    };

    for k in 1..=4 {
        let path = Scenario {
            positions: vec![vec![[0.3 * k as f64, 0., 0.]]],
        };
        let plan = fleet.step(&[state], &[path], &[], SqpSettings::default())?;
        assert_eq!(plan.warm_started, k > 1);
        state = model.estimate(state, plan.steps[0].states[0].position)?;
    }
    Ok(())
}

#[test]
fn the_closest_point_need_not_be_representable_as_a_step_fraction() -> Result<(), Error> {
    for (scale, radius) in [(1., 5e-17), (2_f64.powi(54), 1.)] {
        let model = Model {
            max_speed: 50. * scale,
            ..Model::default()
        };
        let fleet = Controller::new(model, vec![])?;
        let start = State {
            position: [-scale, 0., 0.],
            speed: 49. * scale,
            ..State::default()
        };

        let obstacle = Sphere {
            center: [0.; 3],
            radius,
        };
        let result = fleet.replay(&[start], &[Input::default()], &[obstacle]);
        assert_eq!(result, Err(Error::Unsafe));
    }
    Ok(())
}

#[test]
fn link_replay_distinguishes_tangency_from_an_adjacent_range() {
    for (position, distance) in [([2., 6., 3.], 7_f64), ([3., 12., 4.], 13.)] {
        let states = [
            State::default(),
            State {
                position,
                ..State::default()
            },
        ];

        let replay = |range| {
            let link = jkopt_flight::Link {
                agents: [0, 1],
                range,
            };
            Controller::new(Model::default(), vec![link])?.replay(
                &states,
                &[Input::default(); 2],
                &[],
            )
        };

        assert!(replay(distance).is_ok());
        assert_eq!(replay(distance.next_down()), Err(Error::Unsafe));
    }
}
