//! Assignment cardinality, idle motion and replay with prescribed pursuers.

use jkopt::SqpSettings;
use jkopt_flight::{Controller, Error, Input, Link, Model, Pursuer, Scenario, State};

fn at(y: f64) -> State {
    State {
        position: [0., y, 0.],
        ..State::default()
    }
}

fn forecast(roles: &[[f64; 3]], horizon: usize) -> [Scenario; 1] {
    [Scenario {
        positions: vec![roles.to_vec(); horizon],
    }]
}

#[test]
fn excess_roles_and_square_permutations_preserve_distinct_labels() -> Result<(), Error> {
    let states = [at(0.), at(4.)];
    let mut fleet = Controller::new(Model::default(), vec![])?;
    let paths = forecast(&[[1., 4., 0.], [1., 50., 0.], [1., 0., 0.]], 1);
    let plan = fleet.step_rectangular(&states, &paths, &[], SqpSettings::default())?;

    assert_eq!(plan.roles, [Some(2), Some(0)]);
    assert!(matches!(
        fleet.step(&states, &paths, &[], SqpSettings::default()),
        Err(Error::Invalid(_))
    ));
    assert!(fleet.warm_start().is_none());

    let paths = forecast(&[[1., 4., 0.], [1., 0., 0.]], 1);
    let square = fleet.step(&states, &paths, &[], SqpSettings::default())?;
    fleet.reset();
    let rect = fleet.step_rectangular(&states, &paths, &[], SqpSettings::default())?;

    assert_eq!(square.roles, [1, 0]);
    assert_eq!(rect.roles, [Some(1), Some(0)]);
    assert_eq!(square.steps, rect.steps);
    assert_eq!(square.cost, rect.cost);
    Ok(())
}

#[test]
fn spare_agents_hold_without_dropping_effort_or_link_rows() -> Result<(), Error> {
    let states = [at(0.), at(2.), at(4.)];
    let mut fleet = Controller::new(
        Model::default(),
        vec![Link {
            agents: [0, 1],
            range: 2.5,
        }],
    )?;

    let paths = forecast(&[[1., 0., 0.]], 1);
    let plan = fleet.step_rectangular(&states, &paths, &[], SqpSettings::default())?;
    let step = &plan.steps[0];

    assert_eq!(plan.roles, [Some(0), None, None]);
    assert_eq!(&step.states[1..], &states[1..]);
    assert_eq!(&step.inputs[1..], &[Input::default(); 2]);
    assert!(step.states[0].position[0] > 0.8);
    assert_eq!(fleet.replay(&states, &step.inputs, &[])?, step.states);
    assert!((plan.cost - 1. / 11.).abs() <= 1e-6);

    let moving = State {
        speed: 0.2,
        ..at(0.)
    };

    let mut fleet = Controller::new(Model::default(), vec![])?;
    let hold = fleet.step_rectangular(&[moving], &forecast(&[], 1), &[], SqpSettings::default())?;
    assert_eq!(hold.roles, [None]);
    assert!((hold.cost - 0.04).abs() <= 1e-8);
    assert!((hold.cost - fleet.last_report().unwrap().objective).abs() <= 1e-8);
    Ok(())
}

#[test]
fn horizon_reach_changes_which_agent_holds_with_the_same_first_frame() -> Result<(), Error> {
    let states = [
        at(0.),
        State {
            position: [-2., 1.2, 0.],
            speed: 1.,
            ..State::default()
        },
    ];

    let mut fleet = Controller::new(
        Model {
            max_thrust: 0.,
            max_turn: 0.,
            max_pitch_rate: 0.,
            ..Model::default()
        },
        vec![],
    )?;

    for (h, roles) in [(1, [Some(0), None]), (3, [None, Some(0)])] {
        let paths = forecast(&[[0.; 3]], h);
        let p = fleet.step_rectangular(&states, &paths, &[], SqpSettings::default())?;
        assert_eq!(p.roles, roles);
        assert!(p.steps.iter().all(|step| step.states[1].position[1] >= 1.));
    }
    Ok(())
}

#[test]
fn a_moving_pursuer_limits_progress_and_cannot_pass_through_an_idle_agent() -> Result<(), Error> {
    let mut fleet = Controller::new(Model::default(), vec![])?;
    let states = [at(0.)];
    let paths = forecast(&[[1.9, 0., 0.]], 1);
    let track = Pursuer {
        positions: vec![[2.1, 0., 0.], [2., 0., 0.]],
        radius: 0.75,
    };
    let plan = fleet.step_avoiding(&states, &paths, &[], &[track], SqpSettings::default())?;

    assert!((1.24..=1.25).contains(&plan.steps[0].states[0].position[0]));
    let crossing = Pursuer {
        positions: vec![[-2., 0., 0.], [2., 0., 0.]],
        radius: 0.25,
    };
    let stopped = fleet.step_avoiding(
        &states,
        &forecast(&[], 1),
        &[],
        &[crossing],
        SqpSettings {
            iteration_limit: 0,
            ..SqpSettings::default()
        },
    );

    assert!(matches!(stopped, Err(Error::Stopped(_))));
    assert_eq!(
        fleet
            .last_report()
            .unwrap()
            .worst_row
            .as_ref()
            .unwrap()
            .name,
        "pursuer"
    );
    assert!(fleet.warm_start().is_none());
    Ok(())
}

#[test]
fn rejects_inconsistent_rectangles_and_malformed_tracks() -> Result<(), Error> {
    let mut fleet = Controller::new(Model::default(), vec![])?;
    let mut paths = forecast(&[[0.; 3]], 2);
    paths[0].positions[1].clear();

    assert!(matches!(
        fleet.step_rectangular(&[at(0.)], &paths, &[], SqpSettings::default()),
        Err(Error::Invalid(_))
    ));

    let paths = forecast(&[], 1);

    for track in [
        Pursuer {
            positions: vec![[2.; 3]],
            radius: 1.,
        },
        Pursuer {
            positions: vec![[2.; 3], [f64::NAN; 3]],
            radius: 1.,
        },
        Pursuer {
            positions: vec![[2.; 3]; 2],
            radius: -1.,
        },
        Pursuer {
            positions: vec![[2.; 3]; 2],
            radius: 1e-200,
        },
    ] {
        assert!(matches!(
            fleet.step_avoiding(&[at(0.)], &paths, &[], &[track], SqpSettings::default()),
            Err(Error::Invalid(_))
        ));
    }

    let conflict = Pursuer {
        positions: vec![[0.; 3]; 2],
        radius: 1.,
    };
    assert_eq!(
        fleet.step_avoiding(&[at(0.)], &paths, &[], &[conflict], SqpSettings::default()),
        Err(Error::Unsafe)
    );
    Ok(())
}

#[test]
fn idle_motion_keeps_pairwise_clearance_and_link_range() -> Result<(), Error> {
    let states = [
        State {
            speed: 2.,
            ..at(0.)
        },
        State {
            position: [1.5, 0., 0.],
            ..State::default()
        },
    ];

    let mut fleet = Controller::new(Model::default(), vec![])?;
    let settings = SqpSettings {
        iteration_limit: 0,
        ..SqpSettings::default()
    };

    let idle = forecast(&[], 1);
    let stopped = fleet.step_rectangular(&states, &idle, &[], settings.clone());

    assert!(matches!(stopped, Err(Error::Stopped(_))));
    assert_eq!(
        fleet
            .last_report()
            .unwrap()
            .worst_row
            .as_ref()
            .unwrap()
            .name,
        "separation"
    );

    let mut fleet = Controller::new(
        Model::default(),
        vec![Link {
            agents: [0, 1],
            range: 2.1,
        }],
    )?;
    let stopped = fleet.step_rectangular(&[states[0], at(2.)], &idle, &[], settings);

    assert!(matches!(stopped, Err(Error::Stopped(_))));
    assert_eq!(
        fleet
            .last_report()
            .unwrap()
            .worst_row
            .as_ref()
            .unwrap()
            .name,
        "link"
    );
    Ok(())
}
