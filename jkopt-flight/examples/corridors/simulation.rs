use jkopt::game::{Game, Scoring, routes};
use jkopt::{Settings, SqpSettings};
use jkopt_flight::bridge::{Bridge, Team};
use jkopt_flight::{Controller, Model, State};
use std::time::Duration;

pub const TURNS: usize = 3;

pub struct Tick {
    pub turn: usize,
    pub planned_at: usize,
    pub pairs: usize,
    pub target: [u32; 2],
    pub observed: [u32; 2],
    pub runners: [u32; 2],
    pub contacts: usize,
    pub committed_damage: usize,
    pub lower: f64,
    pub cost: f64,
    pub positions: [[f64; 3]; 2],
}

fn position(square: u32) -> [f64; 3] {
    let turn = f64::from(square / 4);
    let corridor = f64::from(square % 4 / 2);
    let lane = f64::from(square % 2);
    [0.4 * turn, 4. * corridor + 0.1 * lane, 0.02 * turn]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum()
}

fn draw(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*seed >> 11) as f64 / (1_u64 << 53) as f64
}

pub fn run(mut seed: u64, feedback: bool) -> Result<Vec<Tick>, Box<dyn std::error::Error>> {
    let edges: Vec<_> = (0..4 * TURNS as u32)
        .flat_map(|from| {
            let next = (from & !1) + 4;
            [[from, next], [from, next + 1]]
        })
        .filter(|&[from, to]| {
            // At the second fork the right lane has no exit to the left.
            from / 4 != 1 || from % 2 == 0 || to % 2 == 1
        })
        .collect();

    let mut taggers = [0, 2];
    let mut runners = [1, 3];
    let model = Model {
        dt: 0.5,
        drag: 0.04,
        ..Model::default()
    };
    let mut controller = Controller::new(model, vec![])?;
    let mut states = taggers
        .map(|i| State {
            position: position(i),
            speed: 0.8,
            ..State::default()
        })
        .to_vec();

    let mut ticks = Vec::new();

    while ticks.len() < TURNS {
        let planned_at = ticks.len();
        let horizon = TURNS - planned_at;
        let rebuild = |team: [u32; 2]| {
            team.into_iter()
                .map(|start| routes(&edges, start, &[], horizon, 8))
                .collect::<Result<Vec<_>, _>>()
        };
        let game = Game {
            taggers: &rebuild(taggers)?,
            runners: &rebuild(runners)?,
            safe: &[],
            scoring: Scoring::Repeated,
        };
        let solution = game.solve(Settings::default())?;
        let bridge = Bridge {
            game: &game,
            solution: &solution,
            controlled: Team::Taggers,
        };
        let play = bridge.sample([draw(&mut seed), draw(&mut seed)], |i| Some(position(i)))?;
        let plan = controller.step(
            &states,
            std::slice::from_ref(&play.scenario),
            &[],
            SqpSettings {
                time_limit: Some(Duration::from_secs(2)),
                ..SqpSettings::default()
            },
        )?;

        // Disjoint corridors keep each tagger assigned to its own role.
        assert_eq!(plan.roles, [0, 1]);
        let apply = if feedback { 1 } else { horizon };

        for (k, step) in plan.steps.iter().take(apply).enumerate() {
            let turn = ticks.len() + 1;
            let target = std::array::from_fn(|i| game.taggers[i][play.taggers[i]][k + 1]);
            let next_runners = std::array::from_fn(|i| game.runners[i][play.runners[i]][k + 1]);
            states = controller.replay(&states, &step.inputs, &[])?;
            let positions = [states[0].position, states[1].position];
            let observed = std::array::from_fn(|i| {
                let d = |s| distance(positions[i], position(s));
                edges
                    .iter()
                    .filter(|e| e[0] == taggers[i])
                    .map(|e| e[1])
                    .min_by(|&a, &b| d(a).total_cmp(&d(b)))
                    .expect("every nonterminal square has an exit")
            });

            let one_move =
                |before: [u32; 2], after: [u32; 2]| [0, 1].map(|i| vec![vec![before[i], after[i]]]);
            let actual = Game {
                taggers: &one_move(taggers, observed),
                runners: &one_move(runners, next_runners),
                safe: &[],
                scoring: Scoring::Repeated,
            }
            .score(&[0, 0], &[0, 0])?;

            let cost = positions
                .iter()
                .zip(target)
                .zip(&step.inputs)
                .map(|((&p, goal), u)| {
                    distance(p, position(goal))
                        + model.effort
                            * (u.thrust.powi(2) + u.turn_rate.powi(2) + u.pitch_rate.powi(2))
                })
                .sum();
            ticks.push(Tick {
                turn,
                planned_at,
                pairs: solution.taggers.choices.len() * solution.runners.choices.len(),
                target,
                observed,
                runners: next_runners,
                contacts: actual.damage.iter().sum(),
                committed_damage: play.outcome.damage.iter().sum(),
                lower: solution.lower,
                cost,
                positions,
            });
            taggers = observed;
            runners = next_runners;
        }
    }

    Ok(ticks)
}
