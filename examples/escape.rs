//! A simultaneous tag game on a graph. Run with `--witness` for Lean replay.

use jkopt::{
    Settings,
    game::{Game, Scoring, routes},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let edges = [[0, 1], [0, 2], [1, 1], [2, 2]];
    let lanes = routes(&edges, 0, &[], 2, 8)?;
    let exits = routes(&[[3, 1], [3, 2], [1, 4], [2, 4]], 3, &[4], 2, 8)?;

    if std::env::args().nth(1).as_deref() == Some("--witness") {
        let g = Game {
            taggers: &[lanes],
            runners: &[exits],
            safe: &[4],
            scoring: Scoring::Repeated,
        };
        let s = g.solve(Settings::default())?;

        for value in s
            .payoff
            .iter()
            .flatten()
            .chain(&s.taggers.probabilities)
            .chain(&s.runners.probabilities)
            .chain([&s.lower, &s.upper])
        {
            println!("{value}");
        }
        return Ok(());
    }

    for (n, m) in [(1, 3), (3, 1), (2, 3)] {
        let a = vec![lanes.clone(); n];

        let b = vec![exits.clone(); m];
        let g = Game {
            taggers: &a,
            runners: &b,
            safe: &[4],
            scoring: Scoring::Distinct,
        };
        let s = g.solve(Settings::default())?;
        // Independent, fixed draws for reproducible play.
        let tag = s.taggers.sample(0.17)?;
        let run = s.runners.sample(0.81)?;
        let turn = g.score(tag, run)?;

        println!(
            "{n} vs {m}, expected score [{:.3}, {:.3}]",
            s.lower, s.upper
        );
        println!(
            "routes {tag:?} vs {run:?}, damage {:?}, exits {:?}",
            turn.damage, turn.escaped_at
        );
    }
    Ok(())
}
