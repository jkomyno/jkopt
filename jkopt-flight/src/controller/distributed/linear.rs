use jkopt::trajectory::Dual;

use super::projection::{Loss, Row};
use super::{Agent, Budget, Error, Model, Problem, Projection, Report, State, difference, dot};

pub(super) struct Sample {
    // Position, speed, pitch. Heading influences the rollout but has no bound.
    pub state: State,
    pub jac: [Vec<f64>; 5],
}

impl Sample {
    fn new(state: State, k: usize) -> Self {
        Self {
            state,
            jac: std::array::from_fn(|_| vec![0.; 3 * k]),
        }
    }
}

fn trajectory(model: Model, initial: State, commands: &[f64]) -> Result<Vec<Sample>, Error> {
    let frames = commands.as_chunks::<3>().0;
    let mut samples = Vec::with_capacity(frames.len() + 1);
    samples.push(Sample::new(initial, 0));
    let mut state = initial;

    for (k, &u) in frames.iter().enumerate() {
        state = model.advance(state, super::input(u));
        samples.push(Sample::new(state, k + 1));
    }

    for j in 0..commands.len() {
        let first = j / 3;
        let mut x = samples[first].state.components().map(Dual::from);

        for (k, frame) in frames.iter().enumerate().skip(first) {
            let mut u = frame.map(Dual::from);

            if k == first {
                u[j % 3].tangent = 1.;
            }
            x = model.propagate(x, u);

            let [px, py, pz, speed, _, pitch] = x;

            for (row, value) in samples[k + 1]
                .jac
                .iter_mut()
                .zip([px, py, pz, speed, pitch])
            {
                row[j] = value.tangent;
            }
        }
    }

    if samples.iter().any(|s| {
        s.state
            .components()
            .iter()
            .chain(s.jac.iter().flatten())
            .any(|x| !x.is_finite())
    }) {
        return Err(Error::Unsafe);
    }

    Ok(samples)
}

enum RelativeTo {
    Agent(usize),
    Center([f64; 3]),
}

struct Geometry<'a> {
    samples: &'a [Vec<Sample>],
    width: usize,
    margin: f64,
    rows: Vec<Row>,
}

impl Geometry<'_> {
    // Linearize sign * (p_k - q_k) · (p_l - q_l) <= sign * r².
    // A lower bound uses sign -1. Link upper bounds use +1.
    fn constraint(
        &mut self,
        agent: usize,
        other: RelativeTo,
        stages: [usize; 2],
        radius: f64,
        sign: f64,
    ) {
        let relative = |k: usize| {
            let p = self.samples[agent][k].state.position;
            let q = match other {
                RelativeTo::Center(center) => center,
                RelativeTo::Agent(i) => self.samples[i][k].state.position,
            };
            difference(p, q)
        };

        let [k, l] = stages;
        let a = relative(k);
        let b = relative(l);
        let room = sign * (radius.powi(2) - dot(a, b));
        let upper = if room >= 0. {
            (room - self.margin).max(0.)
        } else {
            room - self.margin
        };

        let columns = match other {
            RelativeTo::Center(_) => 3 * l,
            RelativeTo::Agent(_) => 6 * l,
        };

        let mut terms = Vec::with_capacity(columns);

        let mut add = |i: usize, side: f64| {
            let left = &self.samples[i][k].jac;
            let right = &self.samples[i][l].jac;

            for j in 0..right[0].len() {
                let mut derivative = 0.;

                for axis in 0..3 {
                    derivative += a[axis] * right[axis][j];

                    if j < left[axis].len() {
                        derivative += b[axis] * left[axis][j];
                    }
                }
                if derivative != 0. {
                    terms.push((i * self.width + j, sign * side * derivative));
                }
            }
        };
        add(agent, 1.);

        if let RelativeTo::Agent(i) = other {
            add(i, -1.);
        }

        // Even simultaneous extreme changes cannot reach this face.
        let reach = super::TRUST_RADIUS * terms.iter().map(|(_, a)| a.abs()).sum::<f64>();

        if upper.is_finite() && upper > reach {
            return;
        }
        self.rows.push(Row { terms, upper });
    }

    fn coupled(mut self, p: &Problem<'_>) -> Vec<Row> {
        for k in 1..self.samples[0].len() {
            for i in 0..p.states.len() {
                for pair in [[k - 1, k], [k, k]] {
                    if p.model.separation > 0. {
                        for j in 0..i {
                            self.constraint(i, RelativeTo::Agent(j), pair, p.model.separation, -1.);
                        }
                    }
                    for s in p.spheres {
                        self.constraint(i, RelativeTo::Center(s.center), pair, s.radius, -1.);
                    }
                }
            }
            for link in p.links {
                let [i, j] = link.agents;
                self.constraint(i, RelativeTo::Agent(j), [k, k], link.range, 1.);
            }
        }
        self.rows
    }
}

pub(super) fn build(
    p: &Problem<'_>,
    commands: &[f64],
    rho: f64,
    budget: &Budget<'_>,
    report: &mut Report,
) -> Result<(Vec<Agent>, Projection), Error> {
    let n = p.states.len();
    let width = commands.len() / n;
    let mut samples = Vec::with_capacity(n);
    let mut agents = Vec::with_capacity(n);

    // Every forecast has the same quadratic term. Subtract the first one
    // and coordinate a single maximum of the remaining affine differences.
    let mut losses: Vec<_> = (0..p.paths.len())
        .filter(|_| p.paths.len() > 1)
        .map(|_| Loss {
            linear: vec![0.; commands.len()],
            offset: 0.,
        })
        .collect();

    for (i, &initial) in p.states.iter().enumerate() {
        budget.remaining()?;

        let nominal: Vec<_> = commands
            .chunks_exact(3 * n)
            .flat_map(|u| &u[3 * i..3 * i + 3])
            .copied()
            .collect();
        let data = trajectory(p.model, initial, &nominal)?;
        let role = p.roles[i].ok_or(Error::Invalid("distributed role"))?;
        let targets = p.paths[0].positions.iter().map(|frame| frame[role]);

        for (s, loss) in losses.iter_mut().enumerate().skip(1) {
            for ((x, base), frame) in data
                .iter()
                .skip(1)
                .zip(targets.clone())
                .zip(&p.paths[s].positions)
            {
                let a = difference(x.state.position, base);
                let b = difference(x.state.position, frame[role]);
                loss.offset += dot(b, b) - dot(a, a);

                for (axis, d) in difference(base, frame[role]).into_iter().enumerate() {
                    for (j, &v) in x.jac[axis].iter().enumerate() {
                        loss.linear[i * width + j] += 2. * d * v;
                    }
                }
            }
        }

        agents.push(Agent::new(p.model, &nominal, &data, targets, rho, budget)?);
        report.sessions += 1;
        samples.push(data);
    }

    let rows = Geometry {
        samples: &samples,
        width,
        margin: p.margin,
        rows: Vec::new(),
    }
    .coupled(p);
    let projection = Projection::new(commands.len(), rows, losses)?;
    Ok((agents, projection))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn condensed_agent_sensitivities_match_finite_differences() -> Result<(), Error> {
        let model = Model {
            dt: 0.25,
            drag: 0.17,
            ..Model::default()
        };

        let initial = State {
            position: [3., 2., -1.],
            speed: 1.2,
            heading: 1.3,
            pitch: -0.2,
        };

        let commands = [0.6, 0.2, 0.3, 1.3, -0.5, -0.2, 0.3, 0.6, -0.3];
        let samples = trajectory(model, initial, &commands)?;
        let delta = 1e-5;

        for j in 0..commands.len() {
            let run = |change: f64| {
                let mut u = commands;
                u[j] += change;
                let mut x = initial;
                u.as_chunks::<3>()
                    .0
                    .iter()
                    .map(|&v| {
                        x = model.advance(x, super::super::input(v));
                        let [a, b, c] = x.position;
                        [a, b, c, x.speed, x.pitch]
                    })
                    .collect::<Vec<_>>()
            };

            for ((p, m), x) in run(delta).into_iter().zip(run(-delta)).zip(&samples[1..]) {
                for ((a, b), row) in p.into_iter().zip(m).zip(&x.jac) {
                    let approx = (a - b) / (2. * delta);
                    let exact = row.get(j).copied().unwrap_or(0.);
                    assert!((approx - exact).abs() < 1e-8, "({j}) {approx} != {exact}");
                }
            }
        }
        Ok(())
    }
}
