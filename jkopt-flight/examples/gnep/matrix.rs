//! Finite game of terminal braking schedules with shared feasibility constraints.

use jkopt_flight::gnep::{Error, Game, State};

type Controls = Vec<Vec<[f64; 2]>>;

#[derive(Default)]
pub(super) struct Matrix {
    shifted: Option<Controls>,
}

pub(super) struct Decision {
    pub inputs: Vec<[f64; 2]>,
    pub profiles: usize,
    pub feasible: usize,
    pub regret: f64,
}

impl Matrix {
    pub fn step(&mut self, game: &Game<2>, states: &[State<2>]) -> Result<Decision, Error> {
        let players = states.len();
        let mut menu: Vec<_> = [2, 3, 4, game.horizon]
            .map(|steps| braking(game, states, steps))
            .into();

        let evaluate = |controls: &Controls| match game.evaluate(states, controls) {
            Ok(path) => Ok(Some(path.costs)),
            Err(Error::Infeasible) => Ok(None),
            Err(error) => Err(error),
        };

        // A disturbance can invalidate the shifted endpoint.
        if let Some(anchor) = self.shifted.take()
            && evaluate(&anchor)?.is_some()
        {
            menu.push(anchor);
        }

        // Each digit of a profile index selects one player's schedule.
        let choices = menu.len();
        let profile = |index: usize| -> Controls {
            let mut controls = vec![vec![[0.; 2]; players]; game.horizon];
            let mut digits = index;

            for player in 0..players {
                let schedule = &menu[digits % choices];
                digits /= choices;

                for (row, inputs) in controls.iter_mut().zip(schedule) {
                    row[player] = inputs[player];
                }
            }
            controls
        };

        let profiles = choices.pow(players as u32);
        let table: Vec<_> = (0..profiles)
            .map(|index| evaluate(&profile(index)))
            .collect::<Result<_, _>>()?;
        let (index, regret) = select(&table, choices).ok_or(Error::Infeasible)?;
        let mut controls = profile(index);
        let inputs = controls.remove(0);
        controls.push(vec![[0.; 2]; players]);
        self.shifted = Some(controls);

        Ok(Decision {
            inputs,
            profiles,
            feasible: table.iter().flatten().count(),
            regret,
        })
    }
}

fn select(table: &[Option<Vec<f64>>], choices: usize) -> Option<(usize, f64)> {
    let mut best = None;

    for (index, row) in table.iter().enumerate() {
        let Some(costs) = row else { continue };
        let mut regret = 0_f64;
        let mut stride = 1;

        for (player, &cost) in costs.iter().enumerate() {
            let fixed = index - (index / stride % choices) * stride;

            for action in 0..choices {
                if let Some(other) = &table[fixed + action * stride] {
                    regret = regret.max(cost - other[player]);
                }
            }
            stride *= choices;
        }

        // The first profile wins ties, including ties between pure equilibria.
        if best.is_none_or(|(_, smallest)| regret < smallest) {
            best = Some((index, regret));
        }
    }

    best
}

fn braking(game: &Game<2>, states: &[State<2>], steps: usize) -> Controls {
    let mut controls = vec![vec![[0.; 2]; states.len()]; game.horizon];
    let b = game.coupling / (states.len() - 1) as f64;
    let dt = game.dt;
    let h = steps as f64;
    let moment = dt * dt * h * (h * h - 1.) / 12.;

    for axis in 0..2 {
        // Undo (1-b)I + b11ᵀ so each player's two terminal moments are
        // independent of the braking durations chosen by the other players.
        let error = |i: usize| states[i].position[axis] - game.goals[i][axis];
        let scale = b / (1. + game.coupling);
        let position_bias = scale * (0..states.len()).map(error).sum::<f64>();
        let velocity_bias = scale * states.iter().map(|s| s.velocity[axis]).sum::<f64>();

        for (i, state) in states.iter().enumerate() {
            let z = (error(i) - position_bias) / (1. - b);
            let v = (state.velocity[axis] - velocity_bias) / (1. - b);
            let slope = (z + h * dt * v / 2.) / moment;

            for (k, row) in controls[..steps].iter_mut().enumerate() {
                row[i][axis] = -v / (h * dt) + (k as f64 - (h - 1.) / 2.) * slope;
            }
        }
    }

    controls
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_velocity_change_removes_the_shifted_braking_schedule() -> Result<(), Error> {
        let game = Game {
            goals: vec![[0., 0.], [2., 0.]],
            dt: 1.,
            horizon: 8,
            effort: 0.25,
            alpha: 0.005,
            coupling: 0.12,
            separation: 1.,
            max_control: 1.,
        };
        let mut states: Vec<_> = game
            .goals
            .iter()
            .map(|&position| State {
                position,
                velocity: [0.; 2],
            })
            .collect();
        let mut solver = Matrix::default();
        assert_eq!(solver.step(&game, &states)?.profiles, 16);
        assert_eq!(solver.step(&game, &states)?.profiles, 25);

        for state in &mut states {
            state.velocity[1] = 0.12;
        }
        let decision = solver.step(&game, &states)?;
        assert_eq!((decision.profiles, decision.feasible), (16, 16));
        assert_eq!(decision.regret, 0.);
        assert!(decision.inputs.iter().all(|u| u[1] < 0.));
        Ok(())
    }

    #[test]
    fn shared_constraints_can_remove_a_profitable_deviation() {
        // Matching pennies has no pure equilibrium. Removing (1, 1)
        // blocks the only profitable deviation from (0, 1).
        let mut table = [
            Some(vec![0., 1.]),
            Some(vec![1., 0.]),
            Some(vec![1., 0.]),
            Some(vec![0., 1.]),
        ];
        assert_eq!(select(&table, 2), Some((0, 1.)));
        table[3] = None;
        assert_eq!(select(&table, 2), Some((2, 0.)));
    }
}
