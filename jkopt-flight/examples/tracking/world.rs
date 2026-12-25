use std::time::Duration;

use jkopt::trajectory::Report;
use jkopt::{SqpSettings, flight};
use jkopt_flight::motion::{Body, Guidance, Motion, Sampler};
use jkopt_flight::{Controller, Error, Input, Model, Scenario, State};

#[derive(Clone, Copy, Debug)]
pub enum Space {
    Planar,
    Spatial,
}

#[derive(Debug)]
pub struct Tick {
    pub result: Result<(f64, usize), Error>,
    pub warm: bool,
    pub iterations: Option<u64>,
    pub violation: Option<f64>,
    pub position: [f64; 3],
    pub closest_pursuer: f64,
}

enum Fleet {
    Planar(flight::Controller),
    Spatial(Controller),
}

struct Command {
    inputs: Vec<Input>,
    cost: f64,
    worst: usize,
}

impl Fleet {
    fn plan(
        &mut self,
        agents: &[State],
        paths: &[Scenario],
        settings: SqpSettings,
    ) -> Result<Command, Error> {
        match self {
            Self::Spatial(controller) => {
                let plan = controller.step(agents, paths, &[], settings)?;
                Ok(Command {
                    inputs: plan.steps[0].inputs.clone(),
                    cost: plan.cost,
                    worst: plan.worst_scenario,
                })
            }
            Self::Planar(controller) => {
                let agents: Vec<_> = agents
                    .iter()
                    .map(|s| flight::State {
                        position: [s.position[0], s.position[1]],
                        speed: s.speed,
                        heading: s.heading,
                    })
                    .collect();

                let paths: Vec<_> = paths
                    .iter()
                    .map(|path| flight::Scenario {
                        positions: path
                            .positions
                            .iter()
                            .map(|frame| frame.iter().map(|&[x, y, _]| [x, y]).collect())
                            .collect(),
                    })
                    .collect();
                let plan = controller.step(&agents, &paths, &[], settings)?;
                let inputs = plan.steps[0]
                    .inputs
                    .iter()
                    .map(|u| Input {
                        thrust: u.thrust,
                        turn_rate: u.turn_rate,
                        pitch_rate: 0.,
                    })
                    .collect();

                Ok(Command {
                    inputs,
                    cost: plan.cost,
                    worst: plan.worst_scenario,
                })
            }
        }
    }

    fn report(&self) -> Option<&Report> {
        match self {
            Self::Planar(c) => c.last_report(),
            Self::Spatial(c) => c.last_report(),
        }
    }

    fn seeded(&self) -> bool {
        match self {
            Self::Planar(c) => c.warm_start().is_some(),
            Self::Spatial(c) => c.warm_start().is_some(),
        }
    }
}

pub fn budget() -> SqpSettings {
    SqpSettings {
        tolerance: 1e-5,
        iteration_limit: 80,
        time_limit: Some(Duration::from_secs(2)),
        ..SqpSettings::default()
    }
}

fn observed(s: State) -> Body {
    let (sin, cos) = s.heading.sin_cos();
    let (up, horizontal) = s.pitch.sin_cos();
    Body {
        position: s.position,
        velocity: [
            s.speed * horizontal * cos,
            s.speed * horizontal * sin,
            s.speed * up,
        ],
    }
}

pub fn run(
    space: Space,
    seed: u64,
    ticks: usize,
    settings: SqpSettings,
) -> Result<Vec<Tick>, Error> {
    let model = Model {
        dt: 0.4,
        drag: 0.1,
        ..Model::default()
    };
    let (mut fleet, vz) = match space {
        Space::Planar => {
            let planar = flight::Model {
                dt: model.dt,
                drag: model.drag,
                ..flight::Model::default()
            };
            (Fleet::Planar(flight::Controller::new(planar, vec![])?), 0.)
        }
        Space::Spatial => (Fleet::Spatial(Controller::new(model, vec![])?), 0.08),
    };

    let mut agents = [0., 4., 8., 12.].map(|y| State {
        position: [0., y, 0.],
        speed: 0.7,
        ..State::default()
    });

    let mut roles = [12., 8., 4., 0.].map(|y| Body {
        position: [0.2, y, 0.],
        velocity: [0.8, 0., vz],
    });

    let mut pursuers = [2., 10.].map(|y| Body {
        position: [-8., y, 0.],
        velocity: [0.95, 0., 0.],
    });

    let guidance = Guidance {
        gain: 3.,
        max_acceleration: 0.4,
    };

    let mut records = Vec::new();

    for tick in 0..ticks {
        let forecasts = Sampler {
            seed: seed.wrapping_add(tick as u64),
            hypotheses: 2,
            horizon: 2,
            dt: model.dt,
            max_rate: 0.06,
            speed_spread: 0.015,
        }
        .generate(&roles, &pursuers)?;
        let paths: Vec<_> = forecasts.iter().map(|f| f.roles.clone()).collect();
        let warm = fleet.seeded();
        let plan = fleet.plan(&agents, &paths, settings.clone());
        let report = fleet.report();
        let turn = if tick / 12 % 2 == 0 { 0.04 } else { -0.04 };

        for role in &mut roles {
            *role = role.advance(Motion::Turn { rate: turn }, tick, model.dt)?;
        }

        for (pursuer, i) in pursuers.iter_mut().zip([0, 3]) {
            *pursuer = guidance.advance(*pursuer, observed(agents[i]), model.dt)?;
        }

        for (i, agent) in agents.iter_mut().enumerate() {
            let input = plan
                .as_ref()
                .map_or_else(|_| Input::default(), |p| p.inputs[i]);

            let position = model.advance(*agent, input).position;
            *agent = model.estimate(*agent, position)?;
        }

        let mut closest_pursuer = f64::INFINITY;

        for p in &pursuers {
            for agent in &agents {
                let [x, y, z] = std::array::from_fn(|i| p.position[i] - agent.position[i]);
                closest_pursuer = closest_pursuer.min(x.hypot(y).hypot(z));
            }
        }

        records.push(Tick {
            result: plan.map(|p| (p.cost, forecasts[p.worst].labels[0])),
            warm,
            iterations: report.map(|r| r.iterations),
            violation: report.map(|r| r.violation),
            position: agents[0].position,
            closest_pursuer,
        });
    }

    Ok(records)
}
