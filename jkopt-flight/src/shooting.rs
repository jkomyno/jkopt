use std::time::Duration;

use crate::model::difference;
use crate::{Error, Link, Model, Pursuer, Scenario, Sphere, State, Zone};
use jkopt::trajectory::{self, Dual, Method, Shooting, Terms, Trajectory};
use jkopt::{Bounds, SqpSettings};

pub(crate) struct Problem<'a> {
    pub model: Model,
    pub states: &'a [State],
    pub paths: &'a [&'a Scenario],
    pub roles: &'a [Option<usize>],
    pub pursuers: &'a [Pursuer],
    pub margin: f64,
    pub spheres: &'a [Sphere],
    pub zones: &'a [Zone],
    pub links: &'a [Link],
}

fn offset(x: &[Dual], y: &[Dual]) -> [Dual; 3] {
    std::array::from_fn(|i| x[i] - y[i])
}

fn product(a: [Dual; 3], b: [Dual; 3]) -> Dual {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl trajectory::Model for Problem<'_> {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        for ((&state, &control), out) in x
            .as_chunks::<6>()
            .0
            .iter()
            .zip(u.as_chunks::<3>().0)
            .zip(next.as_chunks_mut::<6>().0)
        {
            *out = self.model.propagate(state, control);
        }
    }

    fn stage(&self, t: usize, x: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        let m = self.model;
        let current = x.as_chunks::<6>().0;
        let next = next.as_chunks::<6>().0;

        for &v in u {
            terms.cost(m.effort * v.square());
        }

        for (i, state) in next.iter().enumerate() {
            terms.bound("speed", state[3], 0., m.max_speed);
            terms.bound("pitch", state[5], -m.max_pitch, m.max_pitch);

            if let Some(role) = self.roles[i] {
                for (s, path) in self.paths.iter().enumerate() {
                    let target = path.positions[t][role].map(Dual::from);
                    let d = offset(state, &target);
                    terms.loss(s, product(d, d));
                }
            } else {
                let hold = self.states[i].position.map(Dual::from);
                let d = offset(state, &hold);
                terms.cost(product(d, d));
            }

            for zone in self.zones {
                zone.constrain_interval(
                    t,
                    [current[i][0], current[i][1]],
                    [state[0], state[1]],
                    self.margin,
                    terms,
                );
            }
            for pursuer in self.pursuers {
                let start = pursuer.positions[t].map(Dual::from);
                let end = pursuer.positions[t + 1].map(Dual::from);
                terms.miss_distance_chord(
                    "pursuer",
                    &offset(&current[i], &start),
                    &offset(state, &end),
                    pursuer.radius,
                    self.margin,
                );
            }

            // The observation or preceding endpoint supplies the first coefficient.
            let mut clear = |name, a, b, r: f64| {
                terms.bound(name, product(a, b), r * r, f64::INFINITY);
                terms.bound(name, product(b, b), r * r, f64::INFINITY);
            };

            if m.separation > 0. {
                for j in 0..i {
                    clear(
                        "separation",
                        offset(&current[i], &current[j]),
                        offset(state, &next[j]),
                        m.separation,
                    );
                }
            }

            for sphere in self.spheres {
                let center = sphere.center.map(Dual::from);
                clear(
                    "obstacle",
                    offset(&current[i], &center),
                    offset(state, &center),
                    sphere.radius,
                );
            }
        }

        for link in self.links {
            let [i, j] = link.agents;
            let d = offset(&next[i], &next[j]);
            terms.bound("link", product(d, d), f64::NEG_INFINITY, link.range.powi(2));
        }
    }
}

impl Problem<'_> {
    fn initial(&self) -> Vec<f64> {
        self.states.iter().flat_map(|s| s.components()).collect()
    }

    pub(crate) fn seed_idle_turns(&self, commands: &mut [f64]) {
        let stride = 3 * self.states.len();
        let m = self.model;

        for (i, state) in self.states.iter().enumerate() {
            let Some(role) = self.roles[i] else {
                continue;
            };

            if state.speed != 0.
                || commands
                    .chunks_exact(stride)
                    .any(|frame| frame[3 * i..3 * i + 3] != [0.; 3])
            {
                continue;
            }

            for k in 0..commands.len() / stride {
                let mut delta = [0.; 3];

                for path in self.paths {
                    let d = difference(path.positions[k][role], state.position);

                    for (sum, v) in delta.iter_mut().zip(d) {
                        *sum += v;
                    }
                }

                if delta == [0.; 3] {
                    continue;
                }

                let [x, y, z] = delta;
                let horizontal = x.hypot(y);

                if horizontal > 0. {
                    let (sin, cos) = (y.atan2(x) - state.heading).sin_cos();
                    commands[3 * i + 1] = (sin.atan2(cos) / m.dt).clamp(-m.max_turn, m.max_turn);
                }

                let pitch = z.atan2(horizontal).clamp(-m.max_pitch, m.max_pitch);
                commands[3 * i + 2] =
                    ((pitch - state.pitch) / m.dt).clamp(-m.max_pitch_rate, m.max_pitch_rate);
                break;
            }
        }
    }

    pub fn solve(
        &self,
        mut seed: Vec<f64>,
        method: Method,
        shooting: Shooting,
        settings: SqpSettings,
        trial_budget: Option<&mut dyn FnMut(u64) -> Duration>,
    ) -> Result<trajectory::Solution, Error> {
        self.seed_idle_turns(&mut seed);
        let n = self.states.len();
        let m = self.model;
        let bounds = Bounds::new(
            [0., -m.max_turn, -m.max_pitch_rate].repeat(n),
            [m.max_thrust, m.max_turn, m.max_pitch_rate].repeat(n),
        )
        .map_err(|_| Error::Invalid("control bounds"))?;

        let problem = Trajectory {
            model: self,
            initial: &self.initial(),
            controls: &bounds,
            scenarios: self.paths.len(),
            shooting,
        };
        match (method, trial_budget) {
            (Method::Scp(device), Some(trial_budget)) => {
                problem.solve_bounded_scp(&seed, device, settings, trial_budget)
            }
            _ => problem.solve(&seed, method, settings),
        }
        .map_err(Error::Solver)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spatial_derivatives_match_central_differences() {
        let states = [0., 2.].map(|y| State {
            position: [0., y, 0.1 * y],
            speed: 0.8,
            heading: -0.1,
            pitch: 0.2,
        });

        let paths = [0., 0.5].map(|z| Scenario {
            positions: vec![
                vec![[1., 2., z], [1., 0., 0.]],
                vec![[2., 2., z], [2., 0., 0.]],
            ],
        });

        let problem = Problem {
            model: Model {
                drag: 0.1,
                dt: 0.4,
                ..Model::default()
            },
            states: &states,
            paths: &[&paths[0], &paths[1]],
            spheres: &[Sphere {
                center: [3., 1., -1.],
                radius: 0.5,
            }],
            links: &[Link {
                agents: [0, 1],
                range: 4.,
            }],
            roles: &[Some(1), Some(0)],
            margin: 1e-6,
            zones: &[Zone {
                samples: [0., 1., 2.]
                    .map(|k| crate::Disc {
                        center: [k + 1., -2.],
                        radius: 0.3 + 0.1 * k,
                    })
                    .into(),
            }],
            pursuers: &[Pursuer {
                positions: vec![[-2., 3., 0.], [-1.9, 3., 0.], [-1.8, 3., 0.]],
                radius: 0.4,
            }],
        };
        let trajectory = Trajectory {
            model: &problem,
            initial: &problem.initial(),
            controls: &Bounds::free(6),
            scenarios: 2,
            shooting: Shooting::Single,
        };

        let x = [
            0.6, 0.2, 0.1, 0.7, -0.1, -0.2, 0.4, -0.3, 0.1, 0.5, 0.15, 0.2, 5.,
        ];
        trajectory::check_derivatives(&trajectory, &x);
    }
}
