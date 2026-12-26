//! Compare continuous feedback, one-shot commitment and finite best responses.

mod matrix;

use jkopt_flight::gnep::{Controller, Game, Options, State};

const TICKS: usize = 12;
const IMPULSE_TICK: usize = 3;

enum Policy<'a> {
    Feedback(&'a mut Controller<2>),
    Commitment(&'a [Vec<[f64; 2]>]),
    Matrix(matrix::Matrix),
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!(
        "players\tscenario\tpolicy\ttick\tplayer\tx\ty\tvx\tvy\tux\tuy\tstate_error\tend_error\t\
         stage_cost\tterminal_cost\tplayer_total\ttotal\tprofiles\tfeasible\tregret\t\
         residual\tsaddle_gap\tlower\tupper\tterminal_error\titerations\trounds"
    );

    for players in [2, 4] {
        let game = Game {
            goals: (0..players).map(|i| [2. * i as f64, 0.]).collect(),
            dt: 1.,
            horizon: 8,
            effort: 0.25,
            alpha: 0.005,
            coupling: 0.12,
            separation: 1.,
            max_control: 1.,
        };

        let initial: Vec<_> = (0..players)
            .map(|i| State {
                position: [
                    game.goals[i][0] + [0.4, -0.35, 0.2, -0.5][i],
                    [-0.2, 0.15, 0.25, -0.1][i],
                ],
                velocity: [[0.15, 0.2, -0.12, -0.05][i], [0.1, -0.05, 0.03, -0.08][i]],
            })
            .collect();

        let commitment = Controller::new(game.clone(), Options::default())?
            .step(&initial)?
            .controls;

        for impulse in [0., 0.12] {
            let mut controller = Controller::new(game.clone(), Options::default())?;
            run(&game, &initial, impulse, Policy::Feedback(&mut controller))?;
            run(&game, &initial, impulse, Policy::Commitment(&commitment))?;
            run(&game, &initial, impulse, Policy::Matrix(Default::default()))?;
        }
    }
    Ok(())
}

fn error(state: State<2>, goal: [f64; 2]) -> f64 {
    let [x, y] = state.position;
    let [vx, vy] = state.velocity;
    (x - goal[0]).hypot(y - goal[1]).hypot(vx.hypot(vy))
}

fn run(
    game: &Game<2>,
    initial: &[State<2>],
    impulse: f64,
    mut policy: Policy<'_>,
) -> Result<(), Box<dyn std::error::Error>> {
    let scenario = if impulse == 0. { "nominal" } else { "impulse" };
    let players = initial.len();
    let mut states = initial.to_vec();

    let mut totals = vec![0.; players];
    let mut ceiling = f64::INFINITY;

    for tick in 0..TICKS {
        if tick == IMPULSE_TICK && impulse != 0. {
            for state in &mut states {
                state.velocity[1] += impulse;
            }

            ceiling = f64::INFINITY;
        }

        let mut matrix = "NA\tNA\tNA".to_owned();
        let (name, inputs, report) = match &mut policy {
            Policy::Feedback(controller) => {
                let plan = controller.step(&states)?;
                (
                    "feedback",
                    plan.controls[0].clone(),
                    Some((plan.report, plan.trajectory.terminal_error)),
                )
            }
            Policy::Commitment(controls) => (
                "commitment",
                controls
                    .get(tick)
                    .cloned()
                    .unwrap_or_else(|| vec![[0.; 2]; players]),
                None,
            ),
            Policy::Matrix(solver) => {
                let result = solver.step(game, &states)?;
                matrix = format!(
                    "{}\t{}\t{}",
                    result.profiles, result.feasible, result.regret
                );
                ("matrix", result.inputs, None)
            }
        };

        let costs = game.stage_costs(&states, &inputs)?;
        let next = game.advance(&states, &inputs)?;
        let feedback = if let Some((r, terminal_error)) = report {
            assert!((0.0..1e-6).contains(&r.residual), "tick {tick}, {r:?}");
            assert!(
                r.upper <= ceiling,
                "tick {tick}, upper {} exceeds {ceiling}",
                r.upper
            );
            ceiling = r.lower - game.alpha * costs.iter().sum::<f64>();
            format!(
                "{}\t{}\t{}\t{}\t{terminal_error}\t{}\t{}",
                r.residual, r.saddle_gap, r.lower, r.upper, r.iterations, r.rounds
            )
        } else {
            "NA\tNA\tNA\tNA\tNA\tNA\tNA".to_owned()
        };

        let mut terminal = vec![0.; players];

        for i in 0..players {
            if tick + 1 == TICKS {
                terminal[i] = 0.5 * error(next[i], game.goals[i]).powi(2);
            }
            totals[i] += costs[i] + terminal[i];
        }

        let total: f64 = totals.iter().sum();

        for i in 0..players {
            let [x, y] = states[i].position;
            let [vx, vy] = states[i].velocity;
            let [ux, uy] = inputs[i];
            let state_error = error(states[i], game.goals[i]);
            let end_error = error(next[i], game.goals[i]);
            println!(
                "{players}\t{scenario}\t{name}\t{tick}\t{i}\t{x}\t{y}\t{vx}\t{vy}\t{ux}\t{uy}\t\
                 {state_error}\t{end_error}\t{}\t{}\t{}\t{total}\t{matrix}\t{feedback}",
                costs[i], terminal[i], totals[i]
            );
        }

        states = next;
    }
    Ok(())
}
