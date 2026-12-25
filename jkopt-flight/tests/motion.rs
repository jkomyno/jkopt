//! Check forecast geometry and the simulation input contract.

use std::f64::consts::FRAC_PI_2;

use jkopt::SqpSettings;
use jkopt_flight::motion::{Body, Guidance, Motion, Sampler};
use jkopt_flight::{Controller, Error, Model, State};

fn moving() -> Body {
    Body {
        position: [0.; 3],
        velocity: [1., 0., 0.],
    }
}

fn close(got: [f64; 3], expected: [f64; 3]) {
    for (a, b) in got.into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-12, "got {got:?}, expected {expected:?}");
    }
}

#[test]
fn prediction_starts_one_sample_ahead_and_integrates_acceleration() {
    let body = Body {
        velocity: [1., 2., -1.],
        ..moving()
    };
    assert_eq!(
        body.predict(Motion::Velocity, 2, 0.5).unwrap(),
        [[0.5, 1., -0.5], [1., 2., -1.]]
    );
    let thrust = Motion::Acceleration([2., -4., 1.]);
    let first = body.advance(thrust, 0, 0.5).unwrap();

    close(first.velocity, [2., 0., -0.5]);
    close(first.position, [0.75, 0.5, -0.375]);
    close(body.predict(thrust, 2, 0.5).unwrap()[1], [2., 0., -0.5]);
}

#[test]
fn quarter_circle_has_unit_radius_and_starts_at_the_declared_interval() {
    let body = Body {
        velocity: [FRAC_PI_2, 0., 2.],
        ..moving()
    };
    let turn = body
        .advance(Motion::Turn { rate: FRAC_PI_2 }, 0, 1.)
        .unwrap();

    close(turn.position, [1., 1., 2.]);
    close(turn.velocity, [0., FRAC_PI_2, 2.]);

    let motion = Motion::Maneuver {
        onset: 1,
        rate: -FRAC_PI_2,
    };
    let path = body.predict(motion, 2, 1.).unwrap();

    close(path[0], [FRAC_PI_2, 0., 2.]);
    close(path[1], [FRAC_PI_2 + 1., -1., 4.]);

    let tiny = moving()
        .advance(Motion::Turn { rate: 1e-10 }, 0, 1.)
        .unwrap();
    close(tiny.position, [1., 5e-11, 0.]);
}

#[test]
fn guidance_reacts_to_transverse_motion_and_limits_the_joint_acceleration() {
    let guidance = Guidance {
        gain: 3.,
        max_acceleration: 2.5,
    };

    let target = Body {
        position: [4., 0., 0.],
        velocity: [0., 2., 0.],
    };
    let next = guidance.advance(moving(), target, 1.).unwrap();

    close(next.velocity, [1., 1.5, 0.]);
    close(next.position, [1., 0.75, 0.]);

    let changed = Body {
        velocity: [0., -3., 4.],
        ..target
    };
    let clipped = guidance.advance(moving(), changed, 1.).unwrap();

    close(clipped.velocity, [1., -1.5, 2.]);

    let receding = Body {
        velocity: [2., -1., 0.],
        ..target
    };

    let coast = moving().advance(Motion::Velocity, 0, 1.).unwrap();

    for observed in [
        receding,
        Body::default(),
        Body {
            velocity: [0.; 3],
            ..target
        },
    ] {
        assert_eq!(guidance.advance(moving(), observed, 1.).unwrap(), coast);
    }
}

fn sampler() -> Sampler {
    Sampler {
        seed: 912,
        hypotheses: 4,
        horizon: 3,
        dt: 0.5,
        max_rate: 0.2,
        speed_spread: 0.1,
    }
}

#[test]
fn repeatable_joint_draws_retain_distinct_pursuers_and_original_labels() {
    let sampler = sampler();
    let roles = [Body::default(); 2];
    let pursuers = [moving()];
    let forecasts = sampler.generate(&roles, &pursuers).unwrap();

    assert_eq!(forecasts, sampler.generate(&roles, &pursuers).unwrap());
    assert_ne!(
        forecasts,
        Sampler {
            seed: 913,
            ..sampler
        }
        .generate(&roles, &pursuers)
        .unwrap()
    );
    assert_eq!(forecasts.len(), 4);

    for (label, forecast) in forecasts.iter().enumerate() {
        assert_eq!(forecast.labels, [label]);
        assert_eq!(forecast.roles.positions, vec![vec![[0.; 3]; 2]; 3]);
        assert_eq!(forecast.pursuers.len(), 3);
        assert!(forecast.pursuers.iter().all(|frame| frame.len() == 1));
    }

    let fixed = Sampler {
        speed_spread: 0.,
        max_rate: 0.,
        ..sampler
    };
    let identical = fixed.generate(&[moving()], &pursuers).unwrap();
    assert_eq!(identical.len(), 1);
    assert_eq!(identical[0].labels, [0, 1, 2, 3]);
    assert_eq!(identical[0].roles.positions, identical[0].pursuers);
}

#[test]
fn controller_accepts_the_generated_frames_without_pursuers_as_roles() {
    let sampler = Sampler {
        hypotheses: 1,
        ..sampler()
    };
    let model = Model {
        dt: sampler.dt,
        ..Model::default()
    };
    let mut controller = Controller::new(model, vec![]).unwrap();
    let mut forecasts = sampler
        .generate(&[moving()], &[Body::default(); 2])
        .unwrap();
    let paths = [forecasts.remove(0).roles];
    let states = [State {
        speed: 0.8,
        ..State::default()
    }];
    let plan = controller
        .step(&states, &paths, &[], SqpSettings::default())
        .unwrap();

    assert_eq!(plan.roles, [0]);
    assert_eq!(plan.steps.len(), sampler.horizon);
}

#[test]
fn invalid_inputs_or_excessive_forecasts_are_rejected() {
    let bad = Body {
        velocity: [0., 0., f64::NAN],
        ..moving()
    };

    let s = sampler();

    for sampler in [
        Sampler {
            horizon: usize::MAX,
            ..s
        },
        Sampler {
            hypotheses: usize::MAX,
            ..s
        },
        Sampler {
            horizon: 70_000,
            ..s
        },
        Sampler {
            hypotheses: 257,
            ..s
        },
        Sampler {
            speed_spread: 1.1,
            ..s
        },
        Sampler { dt: 0., ..s },
        Sampler {
            max_rate: f64::NAN,
            ..s
        },
    ] {
        assert!(matches!(
            sampler.generate(&[moving()], &[]),
            Err(Error::Invalid(_))
        ));
    }
    assert!(s.generate(&[moving()], &[bad]).is_err());
    assert!(s.generate(&[], &[moving()]).is_err());
    assert!(moving().predict(Motion::Velocity, usize::MAX, 1.).is_err());
    let future = Motion::Maneuver {
        onset: 5,
        rate: f64::NAN,
    };
    assert!(moving().predict(future, 1, 1.).is_err());
    assert!(
        moving()
            .advance(Motion::Acceleration([f64::MAX; 3]), 0, 2.)
            .is_err()
    );
    let guidance = Guidance {
        gain: -1.,
        max_acceleration: 0.5,
    };
    assert!(guidance.advance(moving(), moving(), 0.1).is_err());
}

#[test]
fn an_indeterminate_gain_cannot_become_a_maximum_command() {
    let target = Body {
        position: [1e300, 0., 0.],
        velocity: [-10., 1e-100, 0.],
    };

    let guidance = Guidance {
        gain: 1e308,
        max_acceleration: 1.,
    };

    assert!(matches!(
        guidance.advance(Body::default(), target, 1.),
        Err(Error::Invalid(_))
    ));
}

#[test]
fn tracks_start_at_the_observation_and_require_complete_finite_frames() {
    let observed = [Body {
        position: [2., 1., 0.],
        ..Body::default()
    }];

    let mut draw = jkopt_flight::motion::Forecast {
        roles: jkopt_flight::Scenario {
            positions: vec![vec![], vec![]],
        },
        pursuers: vec![vec![[2., 2., 0.]], vec![[3., 2., 0.]]],
        labels: vec![0],
    };
    let track = draw.tracks(&observed, 0.6).unwrap().remove(0);

    assert_eq!(track.positions, [[2., 1., 0.], [2., 2., 0.], [3., 2., 0.]]);
    assert_eq!(track.radius, 0.6);
    assert!(draw.tracks(&[], 0.6).is_err());
    assert!(draw.tracks(&observed, f64::NAN).is_err());

    draw.pursuers[1][0][2] = f64::INFINITY;
    assert!(draw.tracks(&observed, 0.6).is_err());
    draw.pursuers.pop();
    assert!(draw.tracks(&observed, 0.6).is_err());
}
