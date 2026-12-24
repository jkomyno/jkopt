//! Two simulated agents follow moving roles. The evaders can turn either way.
//! Pass `--csv` to export the successive plans for the flight notebook.

use std::time::Duration;

use jkopt::SqpSettings;
use jkopt::flight::{Controller, Input, Link, Model, Scenario, State};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let model = Model {
        dt: 0.5,
        drag: 0.05,
        ..Model::default()
    };
    let mut mpc = Controller::new(
        model,
        vec![Link {
            agents: [0, 1],
            range: 4.,
        }],
    )?;

    let mut estimates = [-1., 1.].map(|y| State {
        position: [0., y],
        speed: 1.,
        heading: 0.,
    });

    let mut roles = [1., -1.].map(|y| State {
        position: [1., y],
        speed: 1.,
        heading: 0.,
    });
    let csv = std::env::args().nth(1).as_deref() == Some("--csv");

    if csv {
        println!("tick,stage,agent,role,thrust,turn,worst,cost,warm");
    }

    for tick in 0..5 {
        let turns = [-0.2, 0.2].map(|turn_rate| Input {
            thrust: 0.05,
            turn_rate,
        });

        let paths = turns.map(|u| {
            let mut future = roles;
            let positions = (0..3)
                .map(|_| {
                    future = future.map(|s| model.advance(s, u));
                    future.map(|s| s.position).to_vec()
                })
                .collect();
            Scenario { positions }
        });

        let settings = SqpSettings {
            time_limit: Some(Duration::from_secs(2)),
            ..SqpSettings::default()
        };
        let plan = mpc.step(&estimates, &paths, &[], settings)?;

        if csv {
            for (stage, step) in plan.steps.iter().enumerate() {
                for (agent, input) in step.inputs.iter().enumerate() {
                    println!(
                        "{tick},{stage},{agent},{},{},{},{},{},{}",
                        plan.roles[agent],
                        input.thrust,
                        input.turn_rate,
                        plan.worst_scenario,
                        plan.cost,
                        plan.warm_started,
                    );
                }
            }
        } else {
            println!(
                "tick {tick}, roles {:?}, worst path {}, cost {:.6}, warm {}",
                plan.roles, plan.worst_scenario, plan.cost, plan.warm_started
            );
        }

        roles = roles.map(|s| model.advance(s, turns[plan.worst_scenario]));

        for (estimate, &u) in estimates.iter_mut().zip(&plan.steps[0].inputs) {
            let observed = model.advance(*estimate, u).position;
            *estimate = model.estimate(*estimate, observed)?;
        }
    }
    Ok(())
}
