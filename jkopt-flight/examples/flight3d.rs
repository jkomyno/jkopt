//! Replan for two agents as their reference paths climb and turn.
//! Pass `--csv` to print every planned state and command.

use std::time::Duration;

use jkopt::SqpSettings;
use jkopt_flight::{Controller, Input, Link, Model, Scenario, State};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let model = Model {
        dt: 0.5,
        drag: 0.05,
        ..Model::default()
    };

    let link = Link {
        agents: [0, 1],
        range: 4.,
    };
    let mut fleet = Controller::new(model, vec![link])?;
    let mut agents = [-1., 1.].map(|y| State {
        position: [0., y, 0.],
        speed: 1.,
        ..State::default()
    });

    let mut roles = [1., -1.].map(|y| State {
        position: [1., y, 0.25],
        speed: 1.,
        pitch: 0.1,
        ..State::default()
    });

    let turns = [-0.2, 0.2].map(|turn_rate| Input {
        thrust: 0.05,
        turn_rate,
        pitch_rate: 0.04,
    });
    let csv = std::env::args().nth(1).as_deref() == Some("--csv");

    if csv {
        println!("tick,stage,agent,role,x,y,z,thrust,turn_rate,pitch_rate,worst,cost,warm");
    }

    for tick in 0..5 {
        let paths = turns.map(|input| {
            let mut prediction = roles;
            let positions = (0..3)
                .map(|_| {
                    prediction = prediction.map(|state| model.advance(state, input));
                    prediction.map(|state| state.position).to_vec()
                })
                .collect();
            Scenario { positions }
        });

        let settings = SqpSettings {
            time_limit: Some(Duration::from_secs(2)),
            ..SqpSettings::default()
        };
        let plan = fleet.step(&agents, &paths, &[], settings)?;

        if csv {
            for (stage, step) in plan.steps.iter().enumerate() {
                for (agent, input) in step.inputs.iter().enumerate() {
                    let [x, y, z] = step.states[agent].position;
                    println!(
                        "{tick},{stage},{agent},{},{x},{y},{z},{},{},{},{},{},{}",
                        plan.roles[agent],
                        input.thrust,
                        input.turn_rate,
                        input.pitch_rate,
                        plan.worst_scenario,
                        plan.cost,
                        plan.warm_started,
                    );
                }
            }
        } else {
            println!(
                "tick {tick}, roles {:?}, altitude {:.3} m, worst path {}, cost {:.6}, warm {}",
                plan.roles,
                plan.steps[0].states[0].position[2],
                plan.worst_scenario,
                plan.cost,
                plan.warm_started
            );
        }

        roles = roles.map(|state| model.advance(state, turns[plan.worst_scenario]));

        for (estimate, &input) in agents.iter_mut().zip(&plan.steps[0].inputs) {
            let position = model.advance(*estimate, input).position;
            *estimate = model.estimate(*estimate, position)?;
        }
    }

    Ok(())
}
