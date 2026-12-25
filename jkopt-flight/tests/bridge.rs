//! Joint policy draws, route projection and continuous tracking.

use jkopt::game::{Error, Game, Scoring};
use jkopt::{Settings, SqpSettings};
use jkopt_flight::bridge::{Bridge, Team};
use jkopt_flight::{Controller, Model, State};

#[test]
fn seeded_joint_draws_replay_the_three_corridor_security_bound() -> Result<(), Error> {
    let game = Game {
        taggers: &vec![vec![vec![0, 1, 1], vec![0, 2, 2], vec![0, 3, 3]]; 2],
        runners: &vec![vec![vec![4, 1, 5], vec![4, 2, 5], vec![4, 3, 5]]; 3],
        safe: &[5],
        scoring: Scoring::Distinct,
    };
    let solution = game.solve(Settings::default())?;
    let bridge = Bridge {
        game: &game,
        solution: &solution,
        controlled: Team::Taggers,
    };

    let mut seed = 42_u64;
    let mut draw = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };

    let trials = 16_384;
    let mut total = 0;
    let mut fixed = 0;

    for _ in 0..trials {
        let draws = [draw(), draw()];
        let play = bridge.sample(draws, |lane| Some([1., f64::from(lane), 0.]))?;

        assert_eq!(play.taggers, solution.taggers.sample(draws[0])?);
        assert_eq!(play.runners, solution.runners.sample(draws[1])?);
        assert_ne!(play.taggers[0], play.taggers[1]);
        assert_eq!(play.outcome, game.score(&play.taggers, &play.runners)?);
        total += play.outcome.damage.iter().sum::<usize>();
        fixed += game
            .score(&play.taggers, &[0; 3])?
            .damage
            .iter()
            .sum::<usize>();

        let lanes: Vec<_> = play
            .taggers
            .iter()
            .map(|&i| [1., (i + 1) as f64, 0.])
            .collect();
        assert_eq!(play.scenario.positions, [lanes.clone(), lanes]);
    }

    for response in &solution.runners.choices {
        let mut expected = 0.;

        for (choice, &p) in solution
            .taggers
            .choices
            .iter()
            .zip(&solution.taggers.probabilities)
        {
            expected += p * game.score(choice, response)?.damage.iter().sum::<usize>() as f64;
        }
        assert!(expected + 1e-8 >= solution.lower);
    }

    // Four times the largest standard error for independent scores in [0, 3].
    let tolerance = 4. * 1.5 / f64::from(trials).sqrt();
    let mean = total as f64 / f64::from(trials);
    let fixed_mean = fixed as f64 / f64::from(trials);

    eprintln!(
        "draws={trials} mean={mean} fixed_mean={fixed_mean} tolerance={tolerance} lower={}",
        solution.lower
    );
    assert!((solution.lower - 2.).abs() < 1e-8);
    assert!(fixed_mean + tolerance >= solution.lower);
    assert!(mean + tolerance >= solution.lower, "sample mean {mean}");
    Ok(())
}

#[test]
fn support_skips_unused_routes_and_drives_the_minimax_controller()
-> Result<(), Box<dyn std::error::Error>> {
    let game = Game {
        taggers: &[vec![vec![0, 1], vec![0, 2], vec![0, 3]]],
        runners: &[vec![vec![4, 1], vec![4, 2]]],
        safe: &[],
        scoring: Scoring::Distinct,
    };
    let solution = game.solve(Settings::default())?;
    let bridge = Bridge {
        game: &game,
        solution: &solution,
        controlled: Team::Runners,
    };

    let locate = |square| match square {
        1 => Some([0.; 3]),
        2 => Some([2., 0., 0.]),
        _ => None,
    };
    let paths = bridge.support(Team::Taggers, locate)?;

    assert_eq!(paths.len(), 2);
    assert_eq!(paths, bridge.support(Team::Runners, locate)?);
    assert_eq!(
        bridge.sample([0.1, 0.9], locate)?.scenario.positions,
        [vec![[2., 0., 0.]]]
    );

    let mut fleet = Controller::new(Model::default(), vec![])?;
    let plan = fleet.step(&[State::default()], &paths, &[], SqpSettings::default())?;

    assert_eq!(plan.steps.len(), 1);
    assert!((plan.steps[0].states[0].position[0] - 1.).abs() < 1e-5);
    assert!((plan.cost - 1.1).abs() < 1e-5);
    Ok(())
}

#[test]
fn opponent_menus_need_a_valid_role_map_when_team_sizes_differ() -> Result<(), Error> {
    let game = Game {
        taggers: &[vec![vec![0, 1, 2]]],
        runners: &[vec![vec![4, 1, 5]], vec![vec![4, 3, 5]]],
        safe: &[5],
        scoring: Scoring::Distinct,
    };
    let mut solution = game.solve(Settings::default())?;
    let bridge = Bridge {
        game: &game,
        solution: &solution,
        controlled: Team::Taggers,
    };

    let locate = |square| Some([f64::from(square), 0., 0.]);

    assert!(bridge.support(Team::Runners, locate).is_err());
    assert!(bridge.support_mapped(Team::Runners, |_| 2, locate).is_err());
    let paths = bridge.support_mapped(Team::Runners, |_| 1, locate)?;
    assert_eq!(paths.len(), 1);
    assert_eq!(paths[0].positions, [vec![[3., 0., 0.]], vec![[5., 0., 0.]]]);
    assert!(bridge.sample([0., 0.], |_| None).is_err());
    assert!(
        bridge
            .support(Team::Taggers, |_| Some([f64::NAN; 3]))
            .is_err()
    );

    solution.taggers.probabilities[0] = -1.;
    let invalid = Bridge {
        game: &game,
        solution: &solution,
        controlled: Team::Taggers,
    };
    assert!(invalid.sample([0., 0.], locate).is_err());
    assert!(invalid.support(Team::Taggers, locate).is_err());
    Ok(())
}
