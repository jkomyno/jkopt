//! Exercise the moving exclusion API with simulated observations.

#[path = "../examples/zones/simulation.rs"]
mod simulation;

use jkopt_flight::Error;
use jkopt_flight::hji::{Game, Mesh, Player};
use jkopt_flight::planar::{Disc, Zone};

#[test]
fn the_cover_runs_from_the_requested_horizon_to_terminal_contact() -> Result<(), Error> {
    let game = Game {
        evader: Player {
            speed: 1.,
            max_turn: 1.,
        },
        pursuer: Player {
            speed: 1.5,
            max_turn: 1.5,
        },
        radius: 1.,
        dt: 0.2,
    };
    let grid = game.solve(Mesh {
        steps: 3,
        spacing: 0.1,
        cells: 40,
        bearings: 8,
        turn_samples: 1,
    })?;

    let centers = [[1., 1.], [1.3, 1.], [1.6, 1.]];
    let zone = grid.capture_zone(&centers, 0.01)?;
    zone.validate(2)?;

    for (i, sample) in zone.samples.iter().enumerate() {
        assert_eq!(sample.center, centers[i]);
        assert_eq!(sample.radius, grid.cover_radius(2 - i)? + 0.01);
    }
    assert_eq!(zone.samples[2].radius, game.radius + 0.01);

    for invalid in [
        &[][..],
        &centers[..1],
        &[[0., 0.]; 5],
        &[[1., 0.], [0., f64::NAN]],
    ] {
        assert!(matches!(
            grid.capture_zone(invalid, 0.01),
            Err(Error::Invalid(_))
        ));
    }

    for pad in [
        0.,
        -0.1,
        f64::INFINITY,
        f64::NAN,
        f64::EPSILON / 4.,
        f64::MAX,
    ] {
        assert!(matches!(
            grid.capture_zone(&centers, pad),
            Err(Error::Invalid(_))
        ));
    }
    Ok(())
}

#[test]
fn a_new_observation_at_each_tick_keeps_the_chords_outside_the_moving_cover() -> Result<(), Error> {
    let ticks = simulation::run()?;
    assert_eq!(ticks.len(), 4);
    let mut previous = [0., 0.];
    let mut heading = 0.;
    let mut straight = 0.;

    for (k, tick) in ticks.iter().enumerate() {
        assert_eq!(tick.start.position, previous);
        assert!(tick.input.turn_rate.abs() <= 32.);
        assert_eq!(tick.input.thrust, 0.);
        heading += 0.1 * tick.input.turn_rate;
        let (s, c) = heading.sin_cos();
        let next = [previous[0] + 0.1 * c, previous[1] + 0.1 * s];
        assert_eq!(tick.end.position, next);
        let [a, b] = tick.discs;

        if k > 0 {
            assert_eq!(a, ticks[k - 1].discs[1]);
        }

        for i in 0..=1024 {
            let f = i as f64 / 1024.;
            let relative =
                |j: usize| (1. - f) * (previous[j] - a.center[j]) + f * (next[j] - b.center[j]);

            let radius = (1. - f) * a.radius + f * b.radius;
            assert!(relative(0).hypot(relative(1)) >= radius, "{k} {i}");
        }

        straight = (tick.target[0] - b.center[0]).hypot(tick.target[1] - b.center[1]) - b.radius;
        previous = next;
    }
    assert!(previous[1] < -0.1 && straight < -0.12);
    Ok(())
}

#[test]
fn replay_distinguishes_a_missing_stage_from_a_crossing() -> Result<(), Error> {
    let zone = Zone {
        samples: vec![
            Disc {
                center: [-2., 0.],
                radius: 0.1,
            },
            Disc {
                center: [-2., 0.],
                radius: 0.1,
            },
            Disc {
                center: [2., 0.],
                radius: 0.2,
            },
        ],
    };
    zone.check_interval(0, [0.; 2], [0.; 2])?;
    assert_eq!(zone.check_interval(1, [0.; 2], [0.; 2]), Err(Error::Unsafe));
    assert!(matches!(
        zone.check_interval(usize::MAX, [0.; 2], [0.; 2]),
        Err(Error::Invalid(_))
    ));
    Ok(())
}

#[test]
fn a_spatial_agent_cannot_fly_above_a_planar_zone() -> Result<(), Error> {
    use jkopt_flight::{Controller, Input, Model, Scenario, State};
    let mut fleet = Controller::new(
        Model {
            max_pitch_rate: 0.,
            max_turn: 0.,
            ..Model::default()
        },
        vec![],
    )?;

    let start = [State {
        position: [0., 0., 12.],
        ..State::default()
    }];

    let path = [Scenario {
        positions: vec![vec![[2., 0., 12.]]],
    }];

    let zones = [Zone {
        samples: vec![
            Disc {
                center: [1.7, 0.],
                radius: 0.1,
            },
            Disc {
                center: [1.4, 0.],
                radius: 0.4,
            },
        ],
    }];

    let free = fleet.step(&start, &path, &[], Default::default())?;
    assert!(free.steps[0].states[0].position[0] > 1.4);
    let planned = fleet.step_with_zones(&start, &path, &[], &zones, Default::default())?;
    assert!(!planned.warm_started);
    let frame = &planned.steps[0];
    assert!((0.999..=1.).contains(&frame.states[0].position[0]));
    assert_eq!(
        frame.states,
        fleet.replay_with_zones(&start, &frame.inputs, &[], &zones, 0)?
    );
    let crossing = [Input {
        thrust: 2.,
        ..Input::default()
    }];
    assert_eq!(
        fleet.replay_with_zones(&start, &crossing, &[], &zones, 0),
        Err(Error::Unsafe)
    );

    let invalid = [Zone { samples: vec![] }];
    assert!(matches!(
        fleet.step_with_zones(&start, &path, &[], &invalid, Default::default()),
        Err(Error::Invalid(_))
    ));
    assert!(fleet.warm_start().is_none());
    Ok(())
}
