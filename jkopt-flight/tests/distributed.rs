//! Check consensus against analytically solved fleet problems and physical replay.

use std::f64::consts::PI;
use std::time::Duration;

use jkopt::{SqpSettings, SqpStatus};
use jkopt_flight::distributed::{Options, Planner};
use jkopt_flight::{Controller, Error, Input, Link, Model, Scenario, State};

fn straight() -> Model {
    Model {
        max_turn: 0.,
        max_pitch_rate: 0.,
        ..Model::default()
    }
}

#[test]
fn inward_separation_and_outward_link_each_limit_the_joint_step() -> Result<(), Error> {
    let model = straight();
    let link = Link {
        agents: [0, 1],
        range: 3.,
    };

    for (headings, targets, links, span) in [
        ([0., PI], [1.1, 0.9], vec![], 1.),
        ([PI, 0.], [2.9, -0.9], vec![link], 3.),
    ] {
        let states = [0, 1].map(|i| State {
            position: [2. * i as f64, 0., 0.],
            heading: headings[i],
            ..State::default()
        });

        let paths = [Scenario {
            positions: vec![targets.map(|x| [x, 0., 0.]).to_vec()],
        }];

        let replay = Controller::new(model, links.clone())?;
        let mut planner = Planner::new(model, links, Options::default())?;
        let plan = planner.step(&states, &paths, &[], SqpSettings::default())?;
        let step = &plan.steps[0];
        let next = replay.replay(&states, &step.inputs, &[])?;
        assert_eq!(plan.roles, [1, 0]);
        assert_eq!(step.states, next);

        // Both limits allow one metre of combined travel. Symmetry gives
        // half a metre each and a cost of 2(0.4² + 0.1 × 0.5²).
        for input in &step.inputs {
            assert!((input.thrust - 0.5).abs() < 2e-5, "{step:?}");
        }

        let distance = next[1].position[0] - next[0].position[0];
        assert!((distance - span).abs() < 2e-5, "{next:?}");
        assert!((plan.cost - 0.37).abs() < 2e-5, "{plan:?}");

        let report = planner.last_report();
        assert!(report.sessions > 0);
        assert!(report.solves > report.sessions);
    }
    Ok(())
}

#[test]
fn the_worst_forecast_is_shared_by_the_whole_fleet() -> Result<(), Error> {
    let states = [0., 4.].map(|y| State {
        position: [0., y, 0.],
        ..State::default()
    });

    let path = |lower, upper| Scenario {
        positions: vec![vec![[lower, 0., 0.], [upper, 4., 0.]]],
    };
    let paths = [path(1., 0.), path(1., 0.), path(0., 1.)];
    let mut planner = Planner::new(straight(), vec![], Options::default())?;
    let plan = planner.step(&states, &paths, &[], SqpSettings::default())?;

    // At equal thrust t the loss is (1-t)² + t² + 0.2t².
    // Taking a separate worst case per agent would give t = 1/2.
    assert_eq!(planner.last_report().scenarios, 2);

    for input in &plan.steps[0].inputs {
        assert!((input.thrust - 5. / 11.).abs() < 2e-5, "{plan:?}");
    }
    assert!((plan.cost - 6. / 11.).abs() < 2e-5, "{plan:?}");
    Ok(())
}

#[test]
fn clear_endpoints_cannot_override_the_middle_bernstein_coefficient() -> Result<(), Error> {
    let model = Model {
        max_thrust: 0.,
        ..straight()
    };
    let mut planner = Planner::new(model, vec![], Options::default())?;
    let replay = Controller::new(model, vec![])?;

    // From (2, 0) to (0, 2) the closest range is √2, but the dot
    // product of relative endpoints is zero. The other chord hits zero.
    for [x, y] in [[0_f64, 2_f64], [-2., 0.]] {
        let states = [
            State::default(),
            State {
                position: [2., 0., 0.],
                speed: (x - 2.).hypot(y),
                heading: y.atan2(x - 2.),
                ..State::default()
            },
        ];

        let paths = [Scenario {
            positions: vec![vec![[0.; 3], [x, y, 0.]]],
        }];

        let coast = replay.replay(&states, &[Input::default(); 2], &[]);
        assert_eq!(coast.is_ok(), y > 0.);
        let result = planner.step(&states, &paths, &[], SqpSettings::default());
        assert!(result.is_err(), "{result:?}");
    }
    Ok(())
}

#[test]
fn an_unfinished_consensus_or_expired_budget_cannot_publish_a_plan() -> Result<(), Error> {
    let states = [State::default()];
    let paths = [Scenario {
        positions: vec![vec![[0.3, 0., 0.]], vec![[1.57, 0., 0.]]],
    }];

    let mut capped = Planner::new(
        straight(),
        vec![],
        Options {
            round_limit: 1,
            ..Options::default()
        },
    )?;
    assert!(
        capped
            .step(&states, &paths, &[], SqpSettings::default())
            .is_err()
    );
    assert_eq!(capped.last_report().rounds, 1);

    let mut planner = Planner::new(straight(), vec![], Options::default())?;
    let solve = |planner: &mut Planner| planner.step(&states, &paths, &[], SqpSettings::default());
    let first = solve(&mut planner)?;
    assert!(!first.warm_started);
    // Positions u and 2u+v give the least-squares optimum (0.4, 0.7).
    assert!(
        (first.steps[0].inputs[0].thrust - 0.4).abs() < 2e-5,
        "{first:?}"
    );
    assert!(
        (first.steps[1].inputs[0].thrust - 0.7).abs() < 2e-5,
        "{first:?}"
    );
    assert!((first.cost - 0.0799).abs() < 2e-5, "{first:?}");
    assert!(solve(&mut planner)?.warm_started);
    planner.reset();
    assert!(!solve(&mut planner)?.warm_started);

    let expired = SqpSettings {
        time_limit: Some(Duration::ZERO),
        ..SqpSettings::default()
    };
    assert_eq!(
        planner.step(&states, &paths, &[], expired),
        Err(Error::Stopped(SqpStatus::TimeLimit))
    );
    assert!(!solve(&mut planner)?.warm_started);
    Ok(())
}

#[test]
fn a_small_thrust_can_still_remove_a_large_tracking_error() -> Result<(), Error> {
    let model = Model {
        dt: 100.,
        max_speed: 30.,
        ..straight()
    };
    let mut planner = Planner::new(model, vec![], Options::default())?;
    let paths = [Scenario {
        positions: vec![vec![[0.009, 0., 0.]]],
    }];
    let plan = planner.step(&[State::default()], &paths, &[], SqpSettings::default())?;
    assert!(plan.cost < 1e-10, "{plan:?}");
    assert!((plan.steps[0].inputs[0].thrust - 9e-7).abs() < 1e-12);
    Ok(())
}

#[test]
fn an_active_speed_limit_applies_to_the_whole_horizon() -> Result<(), Error> {
    let states = [State::default()];
    let speed_model = Model {
        max_speed: 0.12,
        ..straight()
    };
    let mut speed = Planner::new(speed_model, vec![], Options::default())?;
    let paths = [Scenario {
        positions: vec![vec![[1., 0., 0.]], vec![[2., 0., 0.]]],
    }];
    let plan = speed.step(&states, &paths, &[], SqpSettings::default())?;

    for frame in plan.steps {
        assert!(
            (frame.states[0].speed - speed_model.max_speed).abs() < 2e-6,
            "{frame:?}"
        );
    }
    Ok(())
}

#[test]
fn an_active_pitch_limit_stops_the_climb() -> Result<(), Error> {
    let climb_model = Model {
        max_pitch: 0.12,
        max_turn: 0.,
        max_thrust: 0.,
        ..Model::default()
    };
    let mut climb = Planner::new(climb_model, vec![], Options::default())?;
    let moving = [State {
        speed: 1.,
        ..State::default()
    }];
    let plan = climb.step(
        &moving,
        &[Scenario {
            positions: vec![vec![[1., 0., 1.]]],
        }],
        &[],
        SqpSettings::default(),
    )?;
    assert!(
        (plan.steps[0].states[0].pitch - climb_model.max_pitch).abs() < 2e-6,
        "{plan:?}"
    );

    Ok(())
}

#[test]
fn a_sphere_stops_a_straight_approach_at_the_near_surface() -> Result<(), Error> {
    let states = [State::default()];
    let sphere = jkopt_flight::Sphere {
        center: [0.8, 0., 0.],
        radius: 0.5,
    };

    let mut planner = Planner::new(straight(), vec![], Options::default())?;
    let result = planner.step(
        &states,
        &[Scenario {
            positions: vec![vec![[1., 0., 0.]]],
        }],
        &[sphere],
        SqpSettings::default(),
    );

    let plan = result.unwrap_or_else(|e| panic!("{e:?} {:?}", planner.last_report()));
    let x = plan.steps[0].states[0].position[0];
    assert!((0.3 - 2e-6..=0.3 + f64::EPSILON).contains(&x), "{plan:?}");
    Ok(())
}

#[test]
fn invalid_options_large_forecasts_and_cancelled_updates_do_no_work() -> Result<(), Error> {
    for penalty in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(
            Planner::new(
                straight(),
                vec![],
                Options {
                    penalty,
                    ..Options::default()
                }
            )
            .is_err()
        );
    }

    let mut planner = Planner::new(straight(), vec![], Options::default())?;
    let states = [State::default()];
    let paths: Vec<_> = (0..5000)
        .map(|k| Scenario {
            positions: vec![vec![[k as f64, 0., 0.]]],
        })
        .collect();
    assert!(matches!(
        planner.step(&states, &paths, &[], SqpSettings::default()),
        Err(Error::Invalid(_))
    ));
    assert_eq!(planner.last_report().sessions, 0);
    let cancel = jkopt::Control::new();
    cancel.cancel();
    let settings = SqpSettings {
        control: Some(cancel),
        ..Default::default()
    };
    assert_eq!(
        planner.step(&states, &paths[..1], &[], settings),
        Err(Error::Stopped(SqpStatus::Interrupted))
    );
    assert_eq!(planner.last_report().sessions, 0);
    Ok(())
}

#[test]
fn separation_can_bind_near_a_box_limit_without_stalling() -> Result<(), Error> {
    for gap in [1.617, 1.8, 2.2] {
        let states = [
            State::default(),
            State {
                position: [gap, 0., 0.],
                heading: PI,
                ..State::default()
            },
        ];

        let paths = [Scenario {
            positions: vec![vec![[0.8, 0., 0.], [gap - 0.8, 0., 0.]]],
        }];

        let mut planner = Planner::new(straight(), vec![], Options::default())?;
        let plan = planner
            .step(&states, &paths, &[], SqpSettings::default())
            .unwrap_or_else(|e| panic!("{gap} {e:?} {:?}", planner.last_report()));

        for u in &plan.steps[0].inputs {
            assert!((u.thrust - (gap - 1.) / 2.).abs() < 2e-6, "{gap} {u:?}");
        }
    }
    Ok(())
}

#[test]
fn the_cost_tolerance_applies_to_the_sum_over_active_pairs() -> Result<(), Error> {
    for n in [4, 8, 16] {
        let states: Vec<_> = (0..n)
            .map(|i| State {
                position: [if i % 2 == 0 { 0. } else { 2. }, 5. * ((i / 2) as f64), 0.],
                heading: if i % 2 == 0 { 0. } else { PI },
                ..State::default()
            })
            .collect();

        let paths = [Scenario {
            positions: vec![
                states
                    .iter()
                    .rev()
                    .map(|s| {
                        let [x, y, z] = s.position;
                        [x + 0.9 * s.heading.cos(), y, z]
                    })
                    .collect(),
            ],
        }];

        let mut planner = Planner::new(straight(), vec![], Options::default())?;
        let settings = SqpSettings::default();
        let plan = planner.step(&states, &paths, &[], settings.clone())?;
        let error = (plan.cost - 0.185 * n as f64).abs();
        assert!(error < settings.tolerance, "{n} agents, error {error:e}");
    }
    Ok(())
}

#[test]
fn climbing_replans_match_joint_sqp_on_shifted_forecasts() -> Result<(), Error> {
    let model = Model {
        dt: 0.3,
        drag: 0.03,
        effort: 0.5,
        ..Model::default()
    };

    let links = vec![Link {
        agents: [0, 1],
        range: 3.,
    }];
    let mut central = Controller::new(model, links.clone())?;
    let mut split = Planner::new(model, links, Options::default())?;
    let mut states: Vec<_> = [0., 2.]
        .map(|y| State {
            position: [0., y, 0.],
            speed: 0.8,
            ..State::default()
        })
        .to_vec();

    for tick in 0..4 {
        let path = |offset: f64| Scenario {
            positions: (1..=3)
                .map(|k| {
                    let t = model.dt * (tick + k) as f64;
                    [2., 0.]
                        .map(|y| [0.9 * t, y + 0.07 * t * t + offset * t, 0.03 * t * t])
                        .to_vec()
                })
                .collect(),
        };
        let paths = [path(0.01), path(-0.01), path(0.01)];
        let reference = central
            .step(&states, &paths, &[], SqpSettings::default())
            .unwrap_or_else(|e| panic!("central {tick}: {e:?} {:?}", central.last_report()));

        let plan = split
            .step(&states, &paths, &[], SqpSettings::default())
            .unwrap_or_else(|e| panic!("split {tick}: {e:?} {:?}", split.last_report()));
        assert_eq!(plan.roles, reference.roles);
        assert_eq!(plan.warm_started, tick > 0);
        assert_eq!(split.last_report().scenarios, 2);
        assert!(
            (plan.cost - reference.cost).abs() < 1e-6,
            "{tick}: {} vs {}",
            plan.cost,
            reference.cost
        );
        states = central.replay(&states, &plan.steps[0].inputs, &[])?;
        assert_eq!(states, plan.steps[0].states);
    }
    Ok(())
}
