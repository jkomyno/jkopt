//! Finite simultaneous tag games through the public Rust API.

use jkopt::Settings;
use jkopt::game::{Error, Game, Scoring, routes};

#[test]
fn matching_corridors_require_mixing() {
    let a = vec![vec![vec![0, 1, 1], vec![0, 2, 2]]];
    let b = vec![vec![vec![3, 1, 4], vec![3, 2, 4]]];
    let g = Game {
        taggers: &a,
        runners: &b,
        safe: &[4],
        scoring: Scoring::Repeated,
    };
    let sol = g.solve(Settings::default()).unwrap();
    assert_eq!(sol.payoff, [vec![1., 0.], vec![0., 1.]]);

    for team in [&sol.taggers, &sol.runners] {
        assert_eq!(team.sample(0.25).unwrap(), [0]);
        assert_eq!(team.sample(0.75).unwrap(), [1]);
        assert!(team.sample(1.).is_err());
        assert!((team.probabilities[0] - 0.5).abs() < 1e-8);
    }

    assert!((sol.lower - 0.5).abs() < 1e-8 && (sol.upper - 0.5).abs() < 1e-8);
}

#[test]
fn escape_has_priority_and_contacts_are_per_runner() {
    let a = vec![vec![vec![0, 1, 1, 4]]; 2];
    let b = vec![
        vec![vec![3, 1, 1, 4]],
        vec![vec![2, 1, 4, 4]],
        vec![vec![4, 4, 4, 4]],
    ];

    let mut g = Game {
        taggers: &a,
        runners: &b,
        safe: &[4],
        scoring: Scoring::Repeated,
    };
    let outcome = g.score(&[0, 0], &[0, 0, 0]).unwrap();
    assert_eq!(outcome.damage, [2, 1, 0]);
    assert_eq!(outcome.escaped_at, [Some(3), Some(2), Some(0)]);
    assert_eq!(g.solve(Settings::default()).unwrap().lower, 3.);
    g.scoring = Scoring::Distinct;
    assert_eq!(g.score(&[0, 0], &[0, 0, 0]).unwrap().damage, [1, 1, 0]);
    assert_eq!(g.solve(Settings::default()).unwrap().upper, 2.);
}

#[test]
fn enumerate_only_legal_escape_paths() {
    let edges = [[0, 1], [0, 2], [1, 3], [2, 2], [3, 0]];
    assert_eq!(routes(&edges, 0, &[3], 3, 8).unwrap(), [vec![0, 1, 3, 3]]);
    assert!(matches!(routes(&edges, 0, &[], 1, 1), Err(Error::TooLarge)));
    assert!(routes(&edges, 0, &[3], 1, 10).is_err());
}

#[test]
fn two_against_three_cover_different_lanes() {
    let a = vec![vec![vec![0, 1, 1], vec![0, 2, 2], vec![0, 3, 3]]; 2];
    let b = vec![vec![vec![4, 1, 5], vec![4, 2, 5], vec![4, 3, 5]]; 3];
    let g = Game {
        taggers: &a,
        runners: &b,
        safe: &[5],
        scoring: Scoring::Distinct,
    };
    let sol = g.solve(Settings::default()).unwrap();
    assert!((sol.lower - 2.).abs() < 1e-8 && (sol.upper - 2.).abs() < 1e-8);
    assert_eq!(sol.taggers.choices.len(), 9);
    assert_eq!(sol.runners.choices.len(), 27);

    for (choice, &p) in sol.taggers.choices.iter().zip(&sol.taggers.probabilities) {
        if p > 1e-8 {
            assert_ne!(choice[0], choice[1]);
        }
    }
}

#[test]
fn reward_for_distinct_runners_changes_the_strategy() {
    let mut g = Game {
        taggers: &[vec![vec![0, 1, 1, 1], vec![0, 2, 3, 8]]],
        runners: &[
            vec![vec![9, 1, 1, 1]],
            vec![vec![9, 2, 0, 0]],
            vec![vec![9, 5, 3, 0]],
        ],
        safe: &[],
        scoring: Scoring::Repeated,
    };
    let repeated = g.solve(Settings::default()).unwrap();
    assert_eq!(repeated.taggers.sample(0.5).unwrap(), [0]);
    assert_eq!(repeated.lower, 3.);
    g.scoring = Scoring::Distinct;
    let distinct = g.solve(Settings::default()).unwrap();
    assert_eq!(distinct.taggers.sample(0.5).unwrap(), [1]);
    assert_eq!(distinct.lower, 2.);
}

#[test]
fn swaps_and_absorbing_exits() {
    let mut g = Game {
        taggers: &[vec![vec![0, 1, 2]]],
        runners: &[vec![vec![1, 0, 0]]],
        safe: &[],
        scoring: Scoring::Repeated,
    };
    assert_eq!(g.score(&[0], &[0]).unwrap().damage, [1]);
    g.safe = &[0];
    assert_eq!(g.solve(Settings::default()).unwrap().upper, 0.);
    assert!(g.score(&[], &[0]).is_err());
    assert!(g.score(&[0], &[1]).is_err());

    for path in [vec![1, 0, 2], vec![1, 1, 2], vec![1, 0], vec![]] {
        let routes = [vec![path]];
        let bad = Game {
            runners: &routes,
            ..g
        };
        assert!(matches!(
            bad.solve(Settings::default()),
            Err(Error::Invalid(_))
        ));
    }
}

#[test]
fn limits_do_not_return_partial_strategies() {
    let a = vec![vec![vec![0, 1], vec![0, 2]]; 21];
    let g = Game {
        taggers: &a,
        runners: &[vec![vec![1, 0]]],
        safe: &[],
        scoring: Scoring::Repeated,
    };
    assert_eq!(g.solve(Settings::default()).unwrap_err(), Error::TooLarge);
    let small = Game {
        taggers: &a[..1],
        ..g
    };

    let control = jkopt::Control::new();
    control.cancel();
    let interrupted = Settings {
        control: Some(control),
        ..Settings::default()
    };
    assert_eq!(
        small.solve(interrupted).unwrap_err(),
        Error::Stopped(jkopt::Status::Interrupted)
    );
    let expired = Settings {
        time_limit: Some(std::time::Duration::ZERO),
        ..Settings::default()
    };
    assert_eq!(
        small.solve(expired).unwrap_err(),
        Error::Stopped(jkopt::Status::TimeLimit)
    );
}
