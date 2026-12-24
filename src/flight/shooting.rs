//! Time-major thrust and turn pairs followed by one worst-case loss.

use super::{
    Budget, Disc, Error, Input, Link, Model, Plan, Scenario, State, Step, difference, dot, finite,
};
use crate::{Bounds, Nlp, SqpSettings, SqpStatus, solve_nlp};

pub(super) struct Problem<'a> {
    pub model: Model,
    pub states: &'a [State],
    pub scenarios: &'a [Scenario],
    pub discs: &'a [Disc],
    pub links: &'a [Link],
    pub roles: &'a [usize],
}

#[derive(Clone, Copy)]
struct Offset {
    position: [f64; 2],
    derivative: [f64; 2],
}

impl Offset {
    fn between(a: (State, State), b: (State, State)) -> Self {
        Self {
            position: difference(a.0.position, b.0.position),
            derivative: difference(a.1.position, b.1.position),
        }
    }

    fn product(self, other: Self) -> (f64, f64) {
        (
            dot(self.position, other.position),
            dot(self.derivative, other.position) + dot(self.position, other.derivative),
        )
    }
}

fn input(&[thrust, turn_rate]: &[f64; 2]) -> Input {
    Input { thrust, turn_rate }
}

impl Problem<'_> {
    fn rows(&self, x: &[f64], column: Option<usize>, mut emit: impl FnMut((f64, f64), f64, f64)) {
        let n = self.states.len();
        let m = self.model;
        let mut current: Vec<_> = self.states.iter().map(|&s| (s, State::default())).collect();
        let mut next = current.clone();

        let mut losses = vec![(0., 0.); self.scenarios.len()];
        let z = x.len() - 1;

        for (t, frame) in x[..z].chunks_exact(2 * n).enumerate() {
            for (i, pair) in frame.as_chunks::<2>().0.iter().enumerate() {
                let (s, d) = current[i];
                let state = m.advance(s, input(pair));
                let k = 2 * (t * n + i);
                let speed = d.speed * (1. - 2. * m.dt * m.drag * s.speed)
                    + m.dt * f64::from(column == Some(k));
                let heading = d.heading + m.dt * f64::from(column == Some(k + 1));
                let (sin, cos) = state.heading.sin_cos();
                let tangent = State {
                    speed,
                    heading,
                    position: [
                        d.position[0] + m.dt * (speed * cos - state.speed * sin * heading),
                        d.position[1] + m.dt * (speed * sin + state.speed * cos * heading),
                    ],
                };
                next[i] = (state, tangent);
                emit((state.speed, speed), 0., m.max_speed);

                for (path, loss) in self.scenarios.iter().zip(&mut losses) {
                    let delta = difference(state.position, path.positions[t][self.roles[i]]);
                    loss.0 += dot(delta, delta);
                    loss.1 += 2. * dot(delta, tangent.position);
                }

                // a.a, a.b and b.b bound squared distance on the entire chord.
                // The initial a.a is checked separately. Later ones repeat b.b.
                let mut clear = |a: Offset, b: Offset, r: f64| {
                    emit(a.product(b), r * r, f64::INFINITY);
                    emit(b.product(b), r * r, f64::INFINITY);
                };

                if m.separation > 0. {
                    for j in 0..i {
                        clear(
                            Offset::between(current[i], current[j]),
                            Offset::between(next[i], next[j]),
                            m.separation,
                        );
                    }
                }

                for disc in self.discs {
                    let fixed = (
                        State {
                            position: disc.center,
                            ..State::default()
                        },
                        State::default(),
                    );
                    clear(
                        Offset::between(current[i], fixed),
                        Offset::between(next[i], fixed),
                        disc.radius,
                    );
                }
            }

            for link in self.links {
                let [i, j] = link.agents;
                let b = Offset::between(next[i], next[j]);
                emit(b.product(b), f64::NEG_INFINITY, link.range.powi(2));
            }

            std::mem::swap(&mut current, &mut next);
        }

        for (loss, d) in losses {
            emit(
                (loss - x[z], d - f64::from(column == Some(z))),
                f64::NEG_INFINITY,
                0.,
            );
        }
    }

    fn replay(&self, x: &[f64]) -> Result<Vec<Step>, Error> {
        let mut steps = Vec::new();
        let mut previous = self.states;

        for frame in x.chunks_exact(2 * self.states.len()) {
            let inputs: Vec<_> = frame.as_chunks::<2>().0.iter().map(input).collect();
            let states = previous
                .iter()
                .zip(&inputs)
                .map(|(&s, &u)| self.model.advance(s, u))
                .collect::<Vec<_>>();
            self.check_interval(previous, &states)?;
            steps.push(Step { inputs, states });
            previous = &steps.last().expect("just appended a step").states;
        }

        Ok(steps)
    }

    fn check_interval(&self, start: &[State], end: &[State]) -> Result<(), Error> {
        for (i, b) in end.iter().enumerate() {
            if !finite(b.position)
                || !b.heading.is_finite()
                || !(0. ..=self.model.max_speed).contains(&b.speed)
            {
                return Err(Error::Unsafe);
            }

            let a = start[i].position;

            for j in 0..i {
                let p = difference(a, start[j].position);
                let q = difference(b.position, end[j].position);

                if !clear_segment(p, q, self.model.separation) {
                    return Err(Error::Unsafe);
                }
            }

            for disc in self.discs {
                if !clear_segment(
                    difference(a, disc.center),
                    difference(b.position, disc.center),
                    disc.radius,
                ) {
                    return Err(Error::Unsafe);
                }
            }
        }
        for link in self.links {
            let [i, j] = link.agents;
            let [dx, dy] = difference(end[i].position, end[j].position);

            if dx.hypot(dy) > link.range {
                return Err(Error::Unsafe);
            }
        }
        Ok(())
    }

    fn seed_idle_turns(&self, commands: &mut [f64]) {
        let stride = 2 * self.states.len();

        // At rest, zero controls give no first-order motion towards a lateral role.
        for (i, state) in self.states.iter().enumerate() {
            if state.speed != 0.
                || commands
                    .chunks_exact(stride)
                    .any(|frame| frame[2 * i] != 0. || frame[2 * i + 1] != 0.)
            {
                continue;
            }

            let mut delta = [0.; 2];

            for path in self.scenarios {
                let [dx, dy] = difference(path.positions[0][self.roles[i]], state.position);
                delta[0] += dx;
                delta[1] += dy;
            }

            if delta != [0., 0.] {
                let bearing = delta[1].atan2(delta[0]) - state.heading;
                let (sin, cos) = bearing.sin_cos();
                commands[2 * i + 1] = (sin.atan2(cos) / self.model.dt)
                    .clamp(-self.model.max_turn, self.model.max_turn);
            }
        }
    }

    pub(super) fn solve(
        &self,
        horizon: usize,
        mut warm: Vec<f64>,
        budget: &Budget<'_>,
    ) -> Result<(Plan, Vec<f64>), Error> {
        self.check_interval(self.states, self.states)?;
        let stride = 2 * self.states.len();
        let z = stride * horizon;
        let warm_started = warm.len() == z;

        if !warm_started {
            warm = vec![0.; z];
        }

        self.seed_idle_turns(&mut warm);
        warm.push(0.);

        let mut lower = Vec::new();
        let mut upper = Vec::new();
        let mut values = Vec::new();
        // A tight link and separation bound can share the same distance.
        let margin = self
            .links
            .iter()
            .map(|link| (link.range.powi(2) - self.model.separation.powi(2)) / 2.)
            .fold(budget.settings.tolerance, f64::min);
        self.rows(&warm, None, |(v, _), lo, hi| {
            values.push(v);
            let room = |slack: f64| {
                if slack >= 0. {
                    margin.min(slack)
                } else {
                    margin
                }
            };
            lower.push(if lo > 0. { lo + room(v - lo) } else { lo });
            upper.push(if hi > 0. {
                (hi - room(hi - v)).max(0.)
            } else {
                hi
            });
        });
        let costs = &values[values.len() - self.scenarios.len()..];
        warm[z] = costs.iter().copied().fold(0., f64::max);
        let rows = Bounds::new(lower, upper).map_err(|_| Error::Invalid("row bounds"))?;
        let mut lower = [0., -self.model.max_turn].repeat(z / 2);
        let mut upper = [self.model.max_thrust, self.model.max_turn].repeat(z / 2);

        lower.push(0.);
        upper.push(f64::INFINITY);
        let vars = Bounds::new(lower, upper).map_err(|_| Error::Invalid("control bounds"))?;
        let settings = SqpSettings {
            time_limit: budget.remaining()?,
            ..budget.settings.clone()
        };
        let result = solve_nlp(self, &warm, &rows, &vars, settings).map_err(Error::Solver)?;

        if result.status != SqpStatus::Converged {
            return Err(Error::Stopped(result.status));
        }

        let mut commands = result.x;
        commands.truncate(z);
        let steps = self.replay(&commands)?;
        let (worst_scenario, loss) = self
            .scenarios
            .iter()
            .enumerate()
            .map(|(index, path)| {
                let mut cost = 0.;

                for (step, targets) in steps.iter().zip(&path.positions) {
                    for (s, &j) in step.states.iter().zip(self.roles) {
                        let delta = difference(s.position, targets[j]);
                        cost += dot(delta, delta);
                    }
                }
                (index, cost)
            })
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or(Error::Invalid("forecast"))?;

        let cost = loss + self.model.effort * commands.iter().map(|u| u * u).sum::<f64>();

        if !cost.is_finite() {
            return Err(Error::Unsafe);
        }

        commands.copy_within(stride.., 0);

        let plan = Plan {
            roles: self.roles.to_vec(),
            steps,
            worst_scenario,
            cost,
            warm_started,
            iterations: result.iterations,
        };
        Ok((plan, commands))
    }
}

fn clear_segment(a: [f64; 2], b: [f64; 2], radius: f64) -> bool {
    let v = difference(b, a);
    let len = dot(v, v);

    if !len.is_finite() {
        return false;
    }
    let t = if len == 0. {
        0.
    } else {
        (-dot(a, v) / len).clamp(0., 1.)
    };
    (a[0] + t * v[0]).hypot(a[1] + t * v[1]) >= radius
}

impl Nlp for Problem<'_> {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let mut outputs = rows.iter_mut();
        self.rows(x, None, |(v, _), _, _| {
            *outputs.next().expect("one slot per row") = v
        });
        let z = x.len() - 1;
        x[z] + self.model.effort * x[..z].iter().map(|v| v * v).sum::<f64>()
    }

    fn derivatives(
        &self,
        x: &[f64],
        gradient: &mut [f64],
        jacobian: &mut Vec<(usize, usize, f64)>,
    ) {
        for (j, g) in gradient.iter_mut().enumerate() {
            *g = if j == x.len() - 1 {
                1.
            } else {
                2. * self.model.effort * x[j]
            };

            let mut i = 0;
            self.rows(x, Some(j), |(_, d), _, _| {
                if d != 0. {
                    jacobian.push((i, j, d));
                }

                i += 1;
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shooting_jacobian_matches_central_differences() {
        let states = [
            State {
                position: [0., 0.],
                speed: 1.,
                heading: 0.2,
            },
            State {
                position: [0., 2.],
                speed: 0.8,
                heading: -0.1,
            },
        ];
        let problem = Problem {
            model: Model {
                drag: 0.1,
                dt: 0.4,
                ..Model::default()
            },
            states: &states,
            scenarios: &[
                Scenario {
                    positions: vec![vec![[1., 2.], [1., 0.]], vec![[2., 2.], [2., 0.]]],
                },
                Scenario {
                    positions: vec![vec![[1., 3.], [1., 1.]], vec![[2., 3.], [2., 1.]]],
                },
            ],
            discs: &[Disc {
                center: [3., 1.],
                radius: 0.5,
            }],
            links: &[Link {
                agents: [0, 1],
                range: 4.,
            }],
            roles: &[1, 0],
        };

        let x = [0.6, 0.2, 0.7, -0.1, 0.4, -0.3, 0.5, 0.15, 5.];
        let mut gradient = [0.; 9];
        let mut jacobian = Vec::new();
        problem.derivatives(&x, &mut gradient, &mut jacobian);

        let mut count = 0;
        problem.rows(&x, None, |_, _, _| count += 1);
        let mut dense = vec![[0.; 9]; count];

        for (i, j, d) in jacobian {
            dense[i][j] += d;
        }

        let h = 1e-5;

        for j in 0..x.len() {
            let evaluate = |delta: f64| {
                let mut trial = x;
                trial[j] += delta;

                let mut values = vec![0.; count];
                let objective = problem.values(&trial, &mut values);
                values.push(objective);
                values
            };
            let plus = evaluate(h);
            let minus = evaluate(-h);

            for (i, row) in dense.iter().chain([&gradient]).enumerate() {
                let numeric = (plus[i] - minus[i]) / (2. * h);
                assert!((numeric - row[j]).abs() < 1e-7, "row {i}, column {j}");
            }
        }
    }
}
