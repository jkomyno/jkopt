use jkopt_flight::Error;
use jkopt_flight::hji::{Game, Mesh, Player};
use jkopt_flight::planar::{Controller, Disc, Input, Model, Scenario, State};

pub struct Tick {
    pub start: State,
    pub end: State,
    pub input: Input,
    pub discs: [Disc; 2],
    pub target: [f64; 2],
}

pub fn run() -> Result<Vec<Tick>, Error> {
    let game = Game {
        evader: Player {
            speed: 1.,
            max_turn: 32.,
        },
        pursuer: Player {
            speed: 1.5,
            max_turn: 32.,
        },
        radius: 2.03,
        dt: 0.1,
    };
    let grid = game.solve(Mesh {
        steps: 4,
        spacing: 0.04,
        cells: 200,
        bearings: 8,
        turn_samples: 16,
    })?;

    let model = Model {
        dt: game.dt,
        max_thrust: 0.,
        max_turn: game.evader.max_turn,
        effort: 0.001,
        ..Model::default()
    };
    let mut controller = Controller::new(model, vec![])?;
    let mut state = State {
        speed: game.evader.speed,
        ..State::default()
    };

    let steps = grid.mesh().steps;
    let centers: Vec<_> = (0..=steps)
        .map(|k| [1.68 - game.pursuer.speed * game.dt * k as f64, 1.8])
        .collect();

    let mut ticks = Vec::with_capacity(steps);

    for k in 0..steps {
        let zone = grid.capture_zone(&centers[k..], 0.02)?;
        let path = Scenario {
            positions: (k + 1..=steps)
                .map(|i| vec![[game.evader.speed * game.dt * i as f64, 0.]])
                .collect(),
        };
        let target = path.positions[0][0];
        let plan = controller.step_with_zones(
            &[state],
            &[path],
            &[],
            std::slice::from_ref(&zone),
            Default::default(),
        )?;

        let input = plan.steps[0].inputs[0];
        let end = model.advance(state, input);
        zone.check_interval(0, state.position, end.position)?;

        ticks.push(Tick {
            start: state,
            end,
            input,
            discs: [zone.samples[0], zone.samples[1]],
            target,
        });
        state = end;
    }

    Ok(ticks)
}
