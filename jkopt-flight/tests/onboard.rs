//! Exercise sensor gates and replay under budget pressure.

use std::f64::consts::PI;
use std::time::Duration;

use jkopt_flight::onboard::{Observation, Onboard, Policy, Selection, Stop};
use jkopt_flight::{Error, Input, Link, Model, Scenario, Sphere, State};

const POLICY: Policy = Policy {
    max_age: Duration::from_millis(20),
    min_quality: 0.75,
    reserve: Duration::from_millis(10),
    attempt_limit: 64,
};

fn observation(states: &[State]) -> Observation<'_> {
    Observation {
        states,
        age: POLICY.max_age,
        quality: POLICY.min_quality,
    }
}

fn start() -> (Onboard, State) {
    let mut fleet = Onboard::new(Model::default(), vec![], POLICY).unwrap();
    // At unit intervals and effort 0.1, the straight-line least squares
    // optimum has distinct thrusts 0.5, 1 and 1.5.
    let paths = [Scenario {
        positions: [0.5, 1.8, 5.15].map(|x| vec![[x, 0., 0.]]).to_vec(),
    }];

    let report = fleet.tick(observation(&[State::default()]), &paths, &[], || {
        Duration::from_secs(1)
    });
    assert_eq!(report.stop, Stop::Accepted);
    let Selection::Fresh(step) = report.selection else {
        panic!("expected an accepted plan at both sensor thresholds");
    };
    assert!((step.inputs[0].thrust - 0.5).abs() < 1e-4);
    assert_eq!(fleet.remaining(), 2);

    (fleet, step.states[0])
}

#[test]
fn each_fallback_replays_one_unused_command_from_the_current_observation() {
    let (mut fleet, mut state) = start();
    state.speed = 0.25;
    state.position[2] = 4.;

    let report = fleet.tick(observation(&[state]), &[], &[], || POLICY.reserve);
    assert_eq!(report.stop, Stop::Pressure);
    assert_eq!(report.attempts, 0);
    let Selection::Previous(second) = report.selection else {
        panic!("expected the second command under pressure");
    };
    assert!((second.inputs[0].thrust - 1.).abs() < 1e-4);
    assert!((second.states[0].speed - 1.25).abs() < 1e-4);
    assert!((second.states[0].position[2] - 4.).abs() < 1e-4);
    assert_eq!(fleet.remaining(), 1);

    let report = fleet.tick(observation(&second.states), &[], &[], || Duration::ZERO);
    assert_eq!(report.stop, Stop::Deadline);
    let Selection::Previous(third) = report.selection else {
        panic!("expected the third command on deadline");
    };
    assert!((third.inputs[0].thrust - 1.5).abs() < 1e-4);
    assert_eq!(fleet.remaining(), 0);

    let report = fleet.tick(observation(&third.states), &[], &[], || Duration::ZERO);
    let Selection::Coast(step) = report.selection else {
        panic!("expected a coast after the last command");
    };
    assert_eq!(step.inputs, [Input::default()]);
    assert_eq!(step.states[0].speed, third.states[0].speed);
}

#[test]
fn a_rejected_forecast_keeps_the_unused_plan() {
    let (mut fleet, state) = start();
    let report = fleet.tick(observation(&[state]), &[], &[], || Duration::from_secs(1));
    assert!(matches!(report.stop, Stop::Rejected(Error::Invalid(_))));
    assert!(matches!(report.selection, Selection::Previous(_)));
    assert_eq!(fleet.remaining(), 1);

    fleet.reset();
    assert_eq!(fleet.remaining(), 0);
    let report = fleet.tick(observation(&[state]), &[], &[], || POLICY.reserve);
    assert!(matches!(report.selection, Selection::Coast(_)));
}

#[test]
fn bad_sensor_data_withholds_all_commands_and_invalidates_the_plan() {
    for (age, quality, expected) in [
        (POLICY.max_age + Duration::from_nanos(1), 1., Stop::Stale),
        (Duration::ZERO, 0.74, Stop::LowQuality),
        (Duration::ZERO, f64::NAN, Stop::LowQuality),
    ] {
        let (mut fleet, state) = start();
        let sample = Observation {
            states: &[state],
            age,
            quality,
        };
        let report = fleet.tick(sample, &[], &[], || Duration::from_secs(1));
        assert_eq!(report.stop, expected);
        assert_eq!(report.attempts, 0);
        assert!(matches!(report.selection, Selection::Unavailable));
        assert_eq!(fleet.remaining(), 0);

        let next = fleet.tick(observation(&[state]), &[], &[], || Duration::ZERO);
        assert!(matches!(next.selection, Selection::Coast(_)));
    }
}

#[test]
fn a_new_sphere_blocks_only_the_interior_of_the_cached_chord() {
    let (mut fleet, state) = start();
    let obstacle = Sphere {
        center: [1.5, 0., 0.],
        radius: 0.125,
    };
    let report = fleet.tick(observation(&[state]), &[], &[obstacle], || POLICY.reserve);
    let Selection::Coast(step) = report.selection else {
        panic!("expected the clear coast to replace the obstructed command");
    };
    assert!((step.states[0].position[0] - 1.).abs() < 1e-4);
    assert_eq!(fleet.remaining(), 0);
}

#[test]
fn crossing_agents_rule_out_both_replay_and_coasting_despite_clear_endpoints() {
    let mut fleet = Onboard::new(Model::default(), vec![], POLICY).unwrap();
    let mut states = [-2., 2.].map(|x| State {
        position: [x, 0., 0.],
        ..State::default()
    });

    let paths = [Scenario {
        positions: vec![vec![states[0].position, states[1].position]; 3],
    }];
    let report = fleet.tick(observation(&states), &paths, &[], || Duration::from_secs(1));
    assert!(matches!(report.selection, Selection::Fresh(_)));
    assert_eq!(fleet.remaining(), 2);

    states[0].speed = 4.;
    states[1].speed = 4.;
    states[1].heading = PI;
    let report = fleet.tick(observation(&states), &[], &[], || POLICY.reserve);
    assert!(matches!(report.selection, Selection::Unavailable));
    assert_eq!(fleet.remaining(), 0);
}

#[test]
fn a_coast_must_preserve_link_range() {
    let link = Link {
        agents: [0, 1],
        range: 3.,
    };
    let mut fleet = Onboard::new(Model::default(), vec![link], POLICY).unwrap();
    let mut states = [State::default(); 2];
    states[1].position[0] = 2.;
    states[1].speed = 1.;
    let report = fleet.tick(observation(&states), &[], &[], || Duration::ZERO);
    assert!(matches!(report.selection, Selection::Coast(_)));

    states[1].speed = 1.1;
    let report = fleet.tick(observation(&states), &[], &[], || Duration::ZERO);
    assert!(matches!(report.selection, Selection::Unavailable));
}

#[test]
fn drag_slows_a_coast_and_a_negative_replayed_speed_blocks_it() {
    let model = Model {
        drag: 0.25,
        ..Model::default()
    };
    let mut fleet = Onboard::new(model, vec![], POLICY).unwrap();
    let mut state = State {
        speed: 2.,
        ..State::default()
    };
    let report = fleet.tick(observation(&[state]), &[], &[], || Duration::ZERO);
    let Selection::Coast(step) = report.selection else {
        panic!("expected a coast under drag");
    };
    assert_eq!(step.inputs, [Input::default()]);
    assert_eq!(step.states[0].speed, 1.);
    assert_eq!(step.states[0].position, [1., 0., 0.]);

    state.speed = 5.;
    let report = fleet.tick(observation(&[state]), &[], &[], || Duration::ZERO);
    assert!(matches!(report.selection, Selection::Unavailable));
}

#[test]
fn an_expired_publication_check_cannot_replace_the_previous_plan() {
    let (mut fleet, state) = start();
    let coast = Model::default().advance(state, Input::default());
    let paths = [Scenario {
        positions: vec![vec![coast.position]],
    }];

    let mut time = [Duration::from_secs(1); 2].into_iter();
    let report = fleet.tick(observation(&[state]), &paths, &[], || {
        time.next().unwrap_or_default()
    });

    assert_eq!(report.attempts, 0);
    assert_eq!(report.stop, Stop::Deadline);
    let Selection::Previous(step) = report.selection else {
        panic!("expired candidate replaced the previous command");
    };
    assert!((step.inputs[0].thrust - 1.).abs() < 1e-4);
    assert_eq!(fleet.remaining(), 1);
}

#[test]
fn a_declined_attempt_and_a_capped_attempt_both_leave_a_checked_coast() {
    let paths = [Scenario {
        positions: vec![vec![[0.1, 0., 0.]]],
    }];

    let policy = Policy {
        attempt_limit: 1,
        ..POLICY
    };
    let mut fleet = Onboard::new(Model::default(), vec![], policy).unwrap();
    let state = [State::default()];

    let mut time = [Duration::from_secs(1); 2].into_iter();
    let expired = fleet.tick(observation(&state), &paths, &[], || {
        time.next().unwrap_or_default()
    });
    assert_eq!(expired.attempts, 0);
    assert_eq!(expired.stop, Stop::Deadline);
    assert!(matches!(expired.selection, Selection::Coast(_)));

    let capped = fleet.tick(observation(&state), &paths, &[], || Duration::from_secs(1));
    assert_eq!(capped.attempts, 1);
    assert_eq!(capped.iterations, 0);
    assert_eq!(
        capped.stop,
        Stop::Rejected(Error::Stopped(jkopt::SqpStatus::IterationLimit))
    );
    assert!(matches!(capped.selection, Selection::Coast(_)));

    let frozen = Policy {
        attempt_limit: 0,
        ..POLICY
    };
    let mut fleet = Onboard::new(Model::default(), vec![], frozen).unwrap();
    let still = [Scenario {
        positions: vec![vec![state[0].position]],
    }];
    let report = fleet.tick(observation(&state), &still, &[], || Duration::from_secs(1));
    assert_eq!(report.attempts, 0);
    assert!(matches!(report.selection, Selection::Fresh(_)));
}

#[test]
fn invalid_clock_and_sensor_configurations_fail_before_the_first_tick() {
    for bad in [
        Policy {
            reserve: Duration::from_secs(1),
            ..POLICY
        },
        Policy {
            min_quality: f64::NAN,
            ..POLICY
        },
        Policy {
            min_quality: -0.5,
            ..POLICY
        },
        Policy {
            min_quality: 1.01,
            ..POLICY
        },
    ] {
        assert!(Onboard::new(Model::default(), vec![], bad).is_err());
    }

    for dt in [1e-20, f64::MAX] {
        assert!(
            Onboard::new(
                Model {
                    dt,
                    ..Model::default()
                },
                vec![],
                POLICY
            )
            .is_err()
        );
    }

    let (mut fleet, mut state) = start();
    state.position[2] = f64::NAN;
    let report = fleet.tick(observation(&[state]), &[], &[], || Duration::ZERO);
    assert_eq!(report.selection, Selection::Unavailable);
    assert!(matches!(report.stop, Stop::Rejected(Error::Invalid(_))));
    assert_eq!(fleet.remaining(), 0);
}
