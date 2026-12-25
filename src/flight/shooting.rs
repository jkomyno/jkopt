//! Flight dynamics, joint tracking and physical replay.

use std::borrow::Cow;

use super::{
    Budget, Cache, Diagnostics, Disc, Error, Input, Link, Model, Plan, Scenario, SeedPolicy,
    SeedSource, ShootingPolicy, State, Step, Zone, difference, dot, finite,
};
use crate::{
    Bounds, SqpSettings,
    trajectory::{self, Dual, Method, SeedQuality, Shooting, Terms, Trajectory},
};

pub(super) struct Problem<'a> {
    pub model: Model,
    pub margin: f64,
    pub states: &'a [State],
    pub scenarios: &'a [Scenario],
    pub unique: &'a [usize],
    pub discs: &'a [Disc],
    pub zones: &'a [Zone],
    pub links: &'a [Link],
    pub roles: &'a [usize],
}

impl State {
    fn components(self) -> [f64; 4] {
        [self.position[0], self.position[1], self.speed, self.heading]
    }

    fn from_dual(values: &[Dual; 4]) -> Self {
        let [x, y, speed, heading] = values.map(|v| v.value);
        Self {
            position: [x, y],
            speed,
            heading,
        }
    }
}

impl Model {
    fn propagate(&self, [x, y, v, angle]: [Dual; 4], [thrust, turn]: [Dual; 2]) -> [Dual; 4] {
        let speed = v + self.dt * (thrust - self.drag * v.square());
        let heading = angle + self.dt * turn;
        let (sin, cos) = heading.sin_cos();
        [
            x + self.dt * speed * cos,
            y + self.dt * speed * sin,
            speed,
            heading,
        ]
    }

    /// Apply one semi-implicit Euler step without clipping or checking limits.
    #[must_use]
    pub fn advance(&self, state: State, input: Input) -> State {
        State::from_dual(&self.propagate(
            state.components().map(Dual::from),
            [input.thrust.into(), input.turn_rate.into()],
        ))
    }
}

fn input(&[thrust, turn_rate]: &[f64; 2]) -> Input {
    Input { thrust, turn_rate }
}

fn offset(x: &[Dual], y: &[Dual]) -> [Dual; 2] {
    [x[0] - y[0], x[1] - y[1]]
}

fn product(a: [Dual; 2], b: [Dual; 2]) -> Dual {
    a[0] * b[0] + a[1] * b[1]
}

impl trajectory::Model for Problem<'_> {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        for ((&state, &control), out) in x
            .as_chunks::<4>()
            .0
            .iter()
            .zip(u.as_chunks::<2>().0)
            .zip(next.as_chunks_mut::<4>().0)
        {
            *out = self.model.propagate(state, control);
        }
    }

    fn stage(&self, t: usize, x: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        let m = self.model;
        let current = x.as_chunks::<4>().0;
        let next = next.as_chunks::<4>().0;

        for &v in u {
            terms.cost(m.effort * v.square());
        }

        for (i, state) in next.iter().enumerate() {
            terms.guarded(
                "speed",
                state[2],
                0.,
                m.max_speed,
                [0., self.margin.min(m.max_speed)],
            );

            for (s, &index) in self.unique.iter().enumerate() {
                let path = &self.scenarios[index];
                let target = path.positions[t][self.roles[i]].map(Dual::from);
                let d = offset(state, &target);
                terms.loss(s, product(d, d));
            }

            // The three Bernstein coefficients bound squared chord distance.
            // The preceding endpoint supplies the first coefficient.
            let mut clear = |name, a, b, r: f64| {
                terms.guarded(name, product(a, b), r * r, f64::INFINITY, [self.margin, 0.]);
                terms.guarded(name, product(b, b), r * r, f64::INFINITY, [self.margin, 0.]);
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

            for disc in self.discs {
                let center = disc.center.map(Dual::from);
                clear(
                    "obstacle",
                    offset(&current[i], &center),
                    offset(state, &center),
                    disc.radius,
                );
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
        }

        for link in self.links {
            let [i, j] = link.agents;
            let b = offset(&next[i], &next[j]);
            terms.guarded(
                "link",
                product(b, b),
                f64::NEG_INFINITY,
                link.range.powi(2),
                [0., self.margin.min(link.range.powi(2))],
            );
        }
    }
}

impl Problem<'_> {
    fn initial(&self) -> Vec<f64> {
        self.states.iter().flat_map(|s| s.components()).collect()
    }

    fn can_seed(&self, x: &[f64]) -> bool {
        // A newly moving zone can put the old endpoint on the far side.
        // Linearizing there may exclude every feasible turn or stop.
        let moving = self
            .zones
            .iter()
            .any(|z| z.samples.windows(2).any(|p| p[0] != p[1]));
        !moving || self.replay(x).is_ok()
    }

    fn replay(&self, x: &[f64]) -> Result<Vec<Step>, Error> {
        let mut steps = Vec::new();
        let mut previous = self.states;

        for (stage, frame) in x.chunks_exact(2 * self.states.len()).enumerate() {
            let inputs: Vec<_> = frame.as_chunks::<2>().0.iter().map(input).collect();
            let states = previous
                .iter()
                .zip(&inputs)
                .map(|(&s, &u)| self.model.advance(s, u))
                .collect::<Vec<_>>();
            self.check_interval(Some(stage), previous, &states)?;
            steps.push(Step { inputs, states });
            previous = &steps.last().expect("just appended a step").states;
        }

        Ok(steps)
    }

    fn check_interval(
        &self,
        stage: Option<usize>,
        start: &[State],
        end: &[State],
    ) -> Result<(), Error> {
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

                if !super::clears_chord(p, q, self.model.separation, self.model.separation) {
                    return Err(Error::Unsafe);
                }
            }

            for disc in self.discs {
                if !super::clears_chord(
                    difference(a, disc.center),
                    difference(b.position, disc.center),
                    disc.radius,
                    disc.radius,
                ) {
                    return Err(Error::Unsafe);
                }
            }

            for zone in self.zones {
                if let Some(k) = stage {
                    zone.check_interval(k, a, b.position)?;
                } else {
                    zone.check_start(a)?;
                }
            }
        }
        for link in self.links {
            let [i, j] = link.agents;
            let offset = difference(end[i].position, end[j].position);

            if !link.in_range(offset) {
                return Err(Error::Unsafe);
            }
        }
        Ok(())
    }

    fn seed_idle_turns(&self, commands: &mut Cow<'_, [f64]>, policy: SeedPolicy) {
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

            // Look past coincident waypoints for a usable initial bearing.
            for k in 0..commands.len() / stride {
                let mut add = |path: &Scenario| {
                    let [dx, dy] = difference(path.positions[k][self.roles[i]], state.position);
                    delta[0] += dx;
                    delta[1] += dy;
                };

                match policy {
                    SeedPolicy::Shifted => self.scenarios.iter().for_each(add),
                    SeedPolicy::Gated => self.unique.iter().for_each(|&j| add(&self.scenarios[j])),
                }

                if delta != [0., 0.] {
                    break;
                }
            }

            if delta != [0., 0.] {
                let bearing = delta[1].atan2(delta[0]) - state.heading;
                let (sin, cos) = bearing.sin_cos();
                commands.to_mut()[2 * i + 1] = (sin.atan2(cos) / self.model.dt)
                    .clamp(-self.model.max_turn, self.model.max_turn);
            }
        }
    }

    fn quality(&self, problem: &Trajectory<'_>, seed: &[f64]) -> Option<SeedQuality> {
        let mut start = self.states.to_vec();
        let mut end = Vec::with_capacity(start.len());
        let mut stage = 0;
        let mut safe = true;

        // Check the same chords as final replay without propagating a second time.
        let score = problem.seed_quality(seed, |next| {
            if safe {
                end.clear();
                end.extend(next.as_chunks::<4>().0.iter().map(State::from_dual));
                safe = self.check_interval(Some(stage), &start, &end).is_ok();
                std::mem::swap(&mut start, &mut end);
                stage += 1;
            }
        })?;

        (safe && (score.objective + score.total).is_finite()).then_some(score)
    }

    fn gated_seed<'a>(
        &self,
        problem: &Trajectory<'_>,
        cache: &'a Cache,
        budget: &Budget<'_>,
    ) -> Result<(SeedSource, Cow<'a, [f64]>), Error> {
        let mut candidates = [
            (
                SeedSource::Cold,
                Cow::Owned(vec![0.; cache.shifted().len()]),
            ),
            (SeedSource::Shifted, Cow::Borrowed(cache.shifted())),
            (SeedSource::Previous, Cow::Borrowed(cache.previous())),
        ];

        let mut scores = [None; 3];

        for i in 0..candidates.len() {
            self.seed_idle_turns(&mut candidates[i].1, SeedPolicy::Gated);

            if candidates[..i]
                .iter()
                .any(|(_, seed)| *seed == candidates[i].1)
            {
                continue;
            }

            budget.remaining()?;

            scores[i] = self.quality(problem, &candidates[i].1);
        }

        // Anchor the tolerance at the most feasible rollout. Pairwise
        // comparisons could allow a second candidate to spend it twice.
        let limit = scores
            .iter()
            .flatten()
            .map(|q| q.violation)
            .fold(f64::INFINITY, f64::min)
            + budget.settings.tolerance;

        let best = scores
            .into_iter()
            .enumerate()
            .filter_map(|(i, score)| {
                let q = score?;
                (q.violation <= limit).then_some((i, q.objective + q.total))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map_or(0, |(i, _)| i);

        let (source, commands) = &mut candidates[best];
        Ok((*source, std::mem::take(commands)))
    }

    fn seed<'a>(
        &self,
        problem: &Trajectory<'_>,
        cache: Option<&'a Cache>,
        policy: SeedPolicy,
        budget: &Budget<'_>,
    ) -> Result<(SeedSource, Cow<'a, [f64]>), Error> {
        let (source, mut seed) = match (policy, cache) {
            (SeedPolicy::Gated, Some(cache)) => return self.gated_seed(problem, cache, budget),
            (SeedPolicy::Shifted, Some(cache)) if self.can_seed(cache.shifted()) => {
                (SeedSource::Shifted, Cow::Borrowed(cache.shifted()))
            }
            _ => {
                let count = problem.controls.len() * self.scenarios[0].positions.len();
                (SeedSource::Cold, Cow::Owned(vec![0.; count]))
            }
        };
        self.seed_idle_turns(&mut seed, policy);
        Ok((source, seed))
    }

    pub(super) fn solve(
        &self,
        cache: Option<&Cache>,
        policy: SeedPolicy,
        method: Method,
        shooting: ShootingPolicy,
        budget: &Budget<'_>,
    ) -> Result<(Vec<f64>, Diagnostics), Error> {
        self.check_interval(None, self.states, self.states)?;
        let n = self.states.len();
        let bounds = Bounds::new(
            [0., -self.model.max_turn].repeat(n),
            [self.model.max_thrust, self.model.max_turn].repeat(n),
        )
        .map_err(|_| Error::Invalid("control bounds"))?;

        let problem = Trajectory {
            model: self,
            initial: &self.initial(),
            controls: &bounds,
            scenarios: self.unique.len(),
            shooting: match shooting {
                ShootingPolicy::Fixed(layout) => layout,
                ShootingPolicy::Adaptive(span) => Shooting::Multiple(span),
            },
        };

        let (seed, commands) = self.seed(&problem, cache, policy, budget)?;
        let settings = SqpSettings {
            time_limit: budget.remaining()?,
            ..budget.settings.clone()
        };
        let (solution, adaptation) = match shooting {
            ShootingPolicy::Fixed(_) => (
                problem
                    .solve(&commands, method, settings)
                    .map_err(Error::Solver)?,
                None,
            ),
            ShootingPolicy::Adaptive(_) => {
                let (solution, adaptation) = problem
                    .solve_adaptive(&commands, method, settings)
                    .map_err(Error::Solver)?;
                (solution, Some(adaptation))
            }
        };
        Ok((
            solution.controls,
            Diagnostics {
                report: solution.report,
                seed,
                adaptation,
            },
        ))
    }

    pub(super) fn plan(
        &self,
        commands: &[f64],
        iterations: u64,
        warm_started: bool,
    ) -> Result<Plan, Error> {
        let steps = self.replay(commands)?;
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

        Ok(Plan {
            roles: self.roles.to_vec(),
            steps,
            worst_scenario,
            cost,
            warm_started,
            iterations,
        })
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
            margin: 0.,
            unique: &[0, 1],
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
            zones: &[Zone {
                samples: [0., 1., 2.]
                    .map(|k| Disc {
                        center: [k + 1., -2.],
                        radius: 0.3 + 0.1 * k,
                    })
                    .into(),
            }],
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
        let bounds = Bounds::free(4);
        let trajectory = Trajectory {
            model: &problem,
            initial: &problem.initial(),
            controls: &bounds,
            scenarios: 2,
            shooting: Shooting::Single,
        };
        trajectory::check_derivatives(&trajectory, &x);
    }
}
