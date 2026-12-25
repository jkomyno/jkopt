//! Check simulated flight through the public controller.

use jkopt::SqpSettings;
use jkopt::flight::{
    Controller, Disc, Error, Input, Link, Model, Scenario, SeedPolicy, SeedSource, State,
};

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
    assert_eq!(mpc.last_seed(), Some(SeedSource::Cold));
    let observed = [at(0.8, 0.)];
    let next = mpc
        .step(&observed, &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(next.warm_started);
    assert_eq!(mpc.last_seed(), Some(SeedSource::Shifted));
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
    assert!(mpc.last_seed().is_none());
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
fn gated_reuse_tracks_the_forecast_and_observation() -> Result<(), Error> {
    let model = Model::default();
    let mut fleet = Controller::new(model, vec![])?.with_seed_policy(SeedPolicy::Gated);
    let initial = [State::default()];
    let path = Scenario {
        positions: vec![vec![[0.25, 0.]], vec![[1.5, 0.]]],
    };
    let first = fleet.step(&initial, &[path.clone(), path], &[], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(!first.warm_started);

    // Translating the observation and forecast together preserves the optimum.
    let translated = [Scenario {
        positions: vec![vec![[3.25, 0.]], vec![[4.5, 0.]]],
    }];
    let repeat = fleet.step(&[at(3., 0.)], &translated, &[], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Previous));
    assert!(repeat.warm_started);
    assert!((first.cost - repeat.cost).abs() < 1e-6);

    // Apply the first command and extend the forecast by holding the second.
    let last = &repeat.steps[1];
    let held = model.advance(last.states[0], last.inputs[0]);
    let advanced = [Scenario {
        positions: vec![vec![last.states[0].position], vec![held.position]],
    }];
    let shifted = fleet.step(
        &repeat.steps[0].states,
        &advanced,
        &[],
        SqpSettings::default(),
    )?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Shifted));
    assert!(shifted.warm_started);

    let stationary = [Scenario {
        positions: vec![vec![[0.; 2]]; 2],
    }];
    let cold = fleet.step(&initial, &stationary, &[], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(!cold.warm_started);
    assert_eq!(cold.cost, 0.);
    Ok(())
}

#[test]
fn gate_rejects_an_unsafe_chord_even_inside_row_tolerance() -> Result<(), Error> {
    use jkopt::SqpStatus;

    let mut fleet = Controller::new(Model::default(), vec![])?.with_seed_policy(SeedPolicy::Gated);
    let initial = [State::default()];
    let path = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    let free = fleet.step(&initial, &path, &[], SqpSettings::default())?;
    assert!(free.steps[0].states[0].position[0] > 1.);

    // Both endpoints are clear. The crossed disc is close enough to the
    // start that the raw Bernstein row misses its bound by less than 1e-6.
    let obstacle = Disc {
        center: [1e-8, 0.],
        radius: 1e-9,
    };

    let limited = SqpSettings {
        iteration_limit: 0,
        ..SqpSettings::default()
    };
    assert_eq!(
        fleet.step(&initial, &path, &[obstacle], limited),
        Err(Error::Stopped(SqpStatus::IterationLimit))
    );
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(fleet.warm_start().is_none());
    Ok(())
}

#[test]
fn gate_discards_a_safe_chord_that_worsens_constraint_violation() -> Result<(), Error> {
    let mut fleet = Controller::new(
        Model {
            max_turn: 0.,
            ..Model::default()
        },
        vec![],
    )?
    .with_seed_policy(SeedPolicy::Gated);

    let initial = [State::default()];
    let path = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    let free = fleet.step(&initial, &path, &[], SqpSettings::default())?;
    assert!(free.steps[0].states[0].position[0] > 1.8);

    // The old straight chord clears the disc by 0.05, but violates the
    // conservative middle Bernstein bound. A cold start satisfies it.
    let obstacle = Disc {
        center: [1., 0.25],
        radius: 0.2,
    };
    let plan = fleet.step(&initial, &path, &[obstacle], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(!plan.warm_started);
    assert!((1.02..1.023).contains(&plan.steps[0].states[0].position[0]));
    Ok(())
}

#[test]
fn a_gate_with_no_safe_seed_still_allows_solver_repair() -> Result<(), Error> {
    let mut fleet = Controller::new(Model::default(), vec![])?.with_seed_policy(SeedPolicy::Gated);
    let initial = [State {
        speed: 1.,
        ..State::default()
    }];

    let path = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    fleet.step(&initial, &path, &[], SqpSettings::default())?;

    // Coasting and accelerating both enter the disc. A turn can avoid it.
    let obstacle = Disc {
        center: [1., 0.1],
        radius: 0.2,
    };
    let repaired = fleet.step(&initial, &path, &[obstacle], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(repaired.steps[0].inputs[0].turn_rate < 0.);
    Ok(())
}

#[test]
fn adaptive_shooting_is_opt_in_and_clears_diagnostics_on_failure() -> Result<(), Error> {
    use jkopt::{Control, SqpStatus, trajectory::Shooting};
    use std::num::NonZeroUsize;

    let span = NonZeroUsize::MIN;
    let mut fleet = Controller::new(Model::default(), vec![])?
        .with_seed_policy(SeedPolicy::Gated)
        .with_adaptive_shooting(span);

    let initial = [State::default()];
    let path = [Scenario {
        positions: vec![vec![[0.; 2]]; 2],
    }];
    fleet.step(&initial, &path, &[], SqpSettings::default())?;
    assert!(fleet.last_adaptation().is_some());

    let control = Control::new();
    control.cancel();
    let cancelled = SqpSettings {
        control: Some(control),
        ..SqpSettings::default()
    };
    assert_eq!(
        fleet.step(&initial, &path, &[], cancelled),
        Err(Error::Stopped(SqpStatus::Interrupted))
    );
    assert!(fleet.last_seed().is_none());
    assert!(fleet.last_adaptation().is_none());
    assert!(fleet.warm_start().is_none());

    let mut fixed = fleet.with_shooting(Shooting::Multiple(span));
    fixed.step(&initial, &path, &[], SqpSettings::default())?;
    assert!(fixed.last_adaptation().is_none());
    assert_eq!(fixed.last_seed(), Some(SeedSource::Cold));
    fixed.reset();
    assert!(fixed.last_seed().is_none());
    Ok(())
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

#[test]
fn shift_keeps_agent_order_across_role_and_scenario_changes() {
    let states = [at(0., 0.), at(0., 3.)];
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let mut path = Scenario {
        positions: vec![
            vec![[0.2, 0.], [0.3, 3.]],
            vec![[1., 0.], [1.5, 3.]],
            vec![[2.5, 0.], [3., 3.]],
        ],
    };
    let first = mpc
        .step(
            &states,
            &[path.clone(), path.clone()],
            &[],
            SqpSettings::default(),
        )
        .unwrap();
    assert_eq!(first.roles, [0, 1]);
    let expected: Vec<_> = [1, 2, 2]
        .into_iter()
        .flat_map(|i| {
            first.steps[i]
                .inputs
                .iter()
                .flat_map(|u| [u.thrust, u.turn_rate])
        })
        .collect();
    assert_eq!(mpc.warm_start(), Some(expected.as_slice()));
    assert_eq!(mpc.last_report().unwrap().active_scenarios, [0, 1]);

    for frame in &mut path.positions {
        frame.reverse();
    }
    let next = mpc
        .step(
            &states,
            std::slice::from_ref(&path),
            &[],
            SqpSettings::default(),
        )
        .unwrap();
    assert!(next.warm_started);
    assert_eq!(next.roles, [1, 0]);
    assert_eq!(mpc.last_report().unwrap().active_scenarios, [0]);
    path.positions.truncate(1);
    let resized = mpc
        .step(&states, &[path], &[], SqpSettings::default())
        .unwrap();
    assert!(!resized.warm_started);
    let single = Scenario {
        positions: vec![vec![[1., 0.]], vec![[2., 0.]]],
    };
    let single = mpc
        .step(&states[..1], &[single], &[], SqpSettings::default())
        .unwrap();
    assert!(!single.warm_started);
    mpc.reset();
    assert!(mpc.warm_start().is_none() && mpc.last_report().is_none());
}

#[test]
fn both_optimizers_solve_the_minimax_game_and_report_failures() {
    use jkopt::{Device, SqpStatus, trajectory::Method};
    let paths = [0., 2.].map(|x| Scenario {
        positions: vec![vec![[x, 0.]]],
    });

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        let mut mpc = Controller::new(Model::default(), vec![])
            .unwrap()
            .with_method(method);
        let plan = mpc
            .step(&[State::default()], &paths, &[], SqpSettings::default())
            .unwrap();
        assert!((plan.cost - 1.1).abs() < 2e-6);
        assert_eq!(mpc.last_report().unwrap().active_scenarios, [0, 1]);
        let limited = SqpSettings {
            iteration_limit: 0,
            ..SqpSettings::default()
        };
        assert_eq!(
            mpc.step(&[at(0.5, 0.)], &paths, &[], limited),
            Err(Error::Stopped(SqpStatus::IterationLimit))
        );
        assert!(mpc.warm_start().is_none());
        assert_eq!(mpc.last_report().unwrap().active_scenarios, [0]);
        assert!(mpc.step(&[], &paths, &[], SqpSettings::default()).is_err());
        assert!(mpc.last_report().is_none());
    }
}

#[test]
fn trust_region_resolves_tied_forecasts_for_four_agents() {
    use jkopt::{Device, trajectory::Method};
    let mut mpc = Controller::new(
        Model {
            drag: 0.05,
            ..Model::default()
        },
        vec![],
    )
    .unwrap()
    .with_method(Method::Scp(Device::Cpu));

    let states = [0., 3., 6., 9.].map(|y| State {
        speed: 0.5,
        ..at(0.5, y)
    });

    let paths = [-0.05, 0.05].map(|offset| Scenario {
        positions: (1..=3)
            .map(|k| {
                [9., 6., 3., 0.]
                    .map(|y| [0.5 + 0.6 * k as f64 + offset, y])
                    .to_vec()
            })
            .collect(),
    });
    let plan = mpc
        .step(&states, &paths, &[], SqpSettings::default())
        .unwrap();
    assert_eq!(plan.roles, [3, 2, 1, 0]);
    assert_eq!(mpc.last_report().unwrap().active_scenarios, [0, 1]);
}

#[test]
fn reordered_forecasts_keep_the_seed_and_original_scenario_labels() {
    let states = [at(0., 0.)];
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let mut paths = [0., 2., 1.].map(|x| Scenario {
        positions: vec![vec![[x, 0.]]],
    });
    mpc.step(&states, &paths, &[], SqpSettings::default())
        .unwrap();
    assert_eq!(mpc.last_report().unwrap().active_scenarios, [0, 1]);
    paths.rotate_right(1);
    let next = mpc
        .step(&states, &paths, &[], SqpSettings::default())
        .unwrap();
    assert!(next.warm_started);
    assert_eq!(mpc.last_report().unwrap().active_scenarios, [1, 2]);
    assert!((next.cost - 1.1).abs() < 2e-6);
}

#[test]
fn bearing_seed_looks_beyond_a_coincident_first_reference() {
    let mut mpc = Controller::new(Model::default(), vec![]).unwrap();
    let path = Scenario {
        positions: vec![vec![[0., 0.]], vec![[0., 2.]]],
    };
    let plan = mpc
        .step(&[State::default()], &[path], &[], SqpSettings::default())
        .unwrap();
    assert!(plan.cost < 4. && plan.steps[1].states[0].position[1] > 0.);
}

mod zones {
    use super::*;
    use jkopt::flight::Zone;

    fn disc(x: f64, radius: f64) -> Disc {
        Disc {
            center: [x, 0.],
            radius,
        }
    }

    #[test]
    fn repeating_a_disc_preserves_cold_and_warm_plans() -> Result<(), Error> {
        let mut fixed = Controller::new(Model::default(), vec![])?;
        let mut moving = Controller::new(Model::default(), vec![])?;
        let states = [State::default()];
        let paths = [Scenario {
            positions: vec![vec![[2., 0.]]],
        }];

        let obstacle = disc(1.5, 0.5);
        let zones = [Zone {
            samples: vec![obstacle; 2],
        }];

        for warm in [false, true] {
            let expected = fixed.step(&states, &paths, &[obstacle], SqpSettings::default())?;
            let plan =
                moving.step_with_zones(&states, &paths, &[], &zones, SqpSettings::default())?;
            assert_eq!(plan, expected);
            assert_eq!(plan.warm_started, warm);
            assert!((0.999..=1.).contains(&plan.steps[0].states[0].position[0]));
        }

        let blocked = moving.step_with_zones(
            &states,
            &paths,
            &[disc(0., 0.5)],
            &zones,
            SqpSettings::default(),
        );
        assert_eq!(blocked, Err(Error::Unsafe));
        assert!(moving.warm_start().is_none());
        Ok(())
    }

    #[test]
    fn malformed_tracks_are_invalid_before_planning() -> Result<(), Error> {
        let mut fleet = Controller::new(Model::default(), vec![])?;
        let paths = [Scenario {
            positions: vec![vec![[1., 0.]]],
        }];

        let start = disc(3., 0.5);

        for samples in [
            vec![],
            vec![start],
            vec![start; 3],
            vec![start, disc(f64::NAN, 0.5)],
            vec![disc(f64::INFINITY, 0.5), start],
            vec![start, disc(4., -0.5)],
            vec![start, disc(4., f64::NAN)],
            vec![start, disc(4., f64::INFINITY)],
        ] {
            let result = fleet.step_with_zones(
                &[State::default()],
                &paths,
                &[],
                &[Zone { samples }],
                SqpSettings::default(),
            );
            assert!(matches!(result, Err(Error::Invalid(_))), "{result:?}");
        }
        Ok(())
    }

    #[test]
    fn a_zone_can_enter_vacated_space_but_cannot_cross_the_next_chord() -> Result<(), Error> {
        let model = Model {
            max_thrust: 0.,
            max_turn: 0.,
            ..Model::default()
        };
        let mut fleet = Controller::new(model, vec![])?;
        let states = [State {
            speed: 2.,
            ..State::default()
        }];

        let paths = [Scenario {
            positions: vec![vec![[2., 0.]], vec![[4., 0.]]],
        }];

        let mut zones = [
            Zone {
                samples: vec![disc(-1., 0.5), disc(0., 0.5), disc(1., 0.5)],
            },
            Zone {
                samples: vec![disc(-1., 0.), disc(0., 0.), disc(6., 0.)],
            },
        ];
        let plan = fleet.step_with_zones(&states, &paths, &[], &zones, SqpSettings::default())?;
        assert_eq!(plan.steps[1].states[0].position, [4., 0.]);

        zones[1].samples[2].radius = 0.5;
        let result = fleet.step_with_zones(&states, &paths, &[], &zones, SqpSettings::default());
        assert!(
            matches!(result, Err(Error::Stopped(_) | Error::Unsafe)),
            "{result:?}"
        );
        assert!(fleet.warm_start().is_none());
        Ok(())
    }
}

#[test]
fn a_new_moving_zone_discards_a_shifted_seed_on_the_far_side() -> Result<(), Error> {
    let mut fleet = Controller::new(
        Model {
            max_turn: 0.,
            ..Model::default()
        },
        vec![],
    )?;

    let start = [State::default()];
    let path = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];

    let track = jkopt::flight::Zone {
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
    };

    let free = fleet.step(&start, &path, &[], SqpSettings::default())?;
    assert!(free.steps[0].states[0].position[0] > 1.8);
    let planned = fleet.step_with_zones(&start, &path, &[], &[track], SqpSettings::default())?;
    assert!(!planned.warm_started);
    assert!((0.999..=1.).contains(&planned.steps[0].states[0].position[0]));
    Ok(())
}

#[test]
fn growth_after_closest_approach_is_rejected_by_transcription_and_replay() -> Result<(), Error> {
    let zone = jkopt::flight::Zone {
        samples: vec![
            Disc {
                center: [1., -0.52],
                radius: 0.1,
            },
            Disc {
                center: [-1., -0.52],
                radius: 0.9,
            },
        ],
    };

    let mut fleet = Controller::new(
        Model {
            max_thrust: 0.,
            max_turn: 0.,
            ..Model::default()
        },
        vec![],
    )?;

    let path = [Scenario {
        positions: vec![vec![[0.; 2]]],
    }];

    let result = fleet.step_with_zones(
        &[State::default()],
        &path,
        &[],
        std::slice::from_ref(&zone),
        SqpSettings::default(),
    );
    assert!(matches!(result, Err(Error::Stopped(_))), "{result:?}");
    assert_eq!(zone.check_interval(0, [0.; 2], [0.; 2]), Err(Error::Unsafe));
    Ok(())
}

#[test]
fn gated_seed_compares_guarded_margins_even_for_a_safe_chord() -> Result<(), Error> {
    let mut fleet = Controller::new(
        Model {
            max_turn: 0.,
            ..Model::default()
        },
        vec![],
    )?
    .with_seed_policy(SeedPolicy::Gated);

    let initial = [State::default()];
    let path = [Scenario {
        positions: vec![vec![[2., 0.]]],
    }];
    let free = fleet.step(&initial, &path, &[], SqpSettings::default())?;
    let x = free.steps[0].states[0].position[0];

    // The middle Bernstein coefficient misses the bare row by half
    // the tolerance. The solver's guard adds another full tolerance.
    let obstacle = Disc {
        center: [1., (x - 1. + 0.04 - 5e-7).sqrt()],
        radius: 0.2,
    };
    let plan = fleet.step(&initial, &path, &[obstacle], SqpSettings::default())?;
    assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    assert!(!plan.warm_started);
    Ok(())
}

#[test]
fn funnel_respects_tight_separation_and_disc_clearance_together() -> Result<(), Error> {
    use jkopt::{Device, SqpGlobalization, SqpStatus, trajectory::Method};

    let model = Model {
        max_turn: 0.,
        ..Model::default()
    };

    let initial = [at(0., 0.), at(1.5, 0.)];
    let paths = [Scenario {
        positions: vec![vec![[1.1, 0.], [1.5, 0.]]],
    }];

    let disc = Disc {
        center: [2.2, 0.],
        radius: 0.5,
    };

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        let mut fleet = Controller::new(model, vec![])?
            .with_method(method)
            .with_globalization(SqpGlobalization::Funnel);
        let plan = fleet.step(&initial, &paths, &[disc], SqpSettings::default())?;
        assert_eq!(plan.roles, [0, 1]);
        let report = fleet.last_report().unwrap();
        assert_eq!(report.status, SqpStatus::Converged);
        assert!(report.violation <= 1e-6 && report.kkt_residual <= 1e-6);

        // The unconstrained thrusts are (1, 0). Separation permits a
        // difference of 0.5 and the disc caps the leading thrust at 0.2.
        // Both limits bind at the minimum. The closest point on each
        // straight chord is its endpoint.
        let step = &plan.steps[0];
        let rear = model.advance(initial[0], step.inputs[0]).position[0];
        let front = model.advance(initial[1], step.inputs[1]).position[0];
        assert!(
            (rear - 0.7).abs() < 1e-5 && (front - 1.7).abs() < 1e-5,
            "{plan:?}"
        );
        assert!(front - rear >= model.separation);
        assert!(disc.center[0] - front >= disc.radius);
    }
    Ok(())
}

#[test]
fn funnel_cold_start_across_parallel_clearance_rows() -> Result<(), Error> {
    use jkopt::{SqpGlobalization, SqpStatus};
    let model = Model {
        drag: 0.05,
        ..Model::default()
    };

    let initial = [0., 1.1].map(|y| State {
        speed: 0.5,
        ..at(0., y)
    });

    let paths = [Scenario {
        positions: (1..=3)
            .map(|k| {
                let x = 0.6 * k as f64;
                vec![[x, 1.1 - 0.4], [x, 0.4]]
            })
            .collect(),
    }];

    for rule in [SqpGlobalization::Merit, SqpGlobalization::Funnel] {
        let mut controller = Controller::new(model, vec![])?.with_globalization(rule);
        let plan = controller.step(&initial, &paths, &[], SqpSettings::default())?;
        let report = controller.last_report().unwrap();
        assert_eq!(report.status, SqpStatus::Converged);
        assert!(report.kkt_residual <= 1e-6);

        for step in &plan.steps {
            let [x, y] = step.states[0].position;
            let [u, v] = step.states[1].position;
            assert!((x - u).hypot(y - v) >= model.separation);
        }
    }
    Ok(())
}

#[test]
fn funnel_adaptive_shooting_replays_every_accepted_segment() -> Result<(), Error> {
    use jkopt::{Device, SqpGlobalization, SqpStatus, trajectory::Method};
    use std::num::NonZeroUsize;
    let model = Model {
        drag: 0.05,
        ..Model::default()
    };

    let initial = State {
        speed: 0.5,
        ..at(0., 0.)
    };

    let paths = [Scenario {
        positions: (1..=4).map(|k| vec![[0.6 * k as f64, 0.1]]).collect(),
    }];

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        let mut fleet = Controller::new(model, vec![])?
            .with_method(method)
            .with_globalization(SqpGlobalization::Funnel)
            .with_adaptive_shooting(NonZeroUsize::MIN);
        let plan = fleet.step(&[initial], &paths, &[], SqpSettings::default())?;
        let report = fleet.last_report().unwrap();
        assert_eq!(report.status, SqpStatus::Converged);
        assert!(report.iterations > 0 && report.kkt_residual <= 1e-6);
        assert!(fleet.last_adaptation().is_some());
        let mut state = initial;

        for step in plan.steps {
            state = model.advance(state, step.inputs[0]);
            assert_eq!(state, step.states[0]);
        }
    }
    Ok(())
}
