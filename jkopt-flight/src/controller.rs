use std::time::{Duration, Instant};

use jkopt::trajectory::{Method, Report, Shooting};
use jkopt::{Bounds, Csr, Precision, Settings, Solver, SqpSettings, SqpStatus, Status};

use crate::model::{difference, dot};
use crate::{Error, Input, Link, Model, State, shooting};

/// Joint role forecast. The first frame is one interval ahead.
#[derive(Clone, Debug, PartialEq)]
pub struct Scenario {
    /// Future positions indexed by interval, then role.
    pub positions: Vec<Vec<[f64; 3]>>,
}

/// Stationary obstacle with clearance included in its radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    /// Cartesian centre.
    pub center: [f64; 3],
    /// Positive exclusion radius.
    pub radius: f64,
}

/// Applied commands and resulting states in the caller's agent order.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    /// One command per agent.
    pub inputs: Vec<Input>,
    /// State after the command.
    pub states: Vec<State>,
}

/// Replayed solution. Apply the first frame before the next observation.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// Verified permutation of zero-based role indices in agent order.
    pub roles: Vec<usize>,
    /// One frame per interval.
    pub steps: Vec<Step>,
    /// Original index of a forecast attaining the largest tracking cost.
    pub worst_scenario: usize,
    /// Replayed worst-case squared tracking error plus effort.
    pub cost: f64,
    /// Whether this solve reused the shifted previous controls.
    pub warm_started: bool,
    /// Accepted optimizer steps.
    pub iterations: u64,
}

/// Stateful planner for a fleet in stable order. Each update solves a first-frame
/// assignment LP, then a local minimax trajectory problem with fixed roles.
#[derive(Debug)]
pub struct Controller {
    pub(crate) model: Model,
    pub(crate) links: Vec<Link>,
    method: Method,
    shooting: Shooting,
    warm: Option<(usize, Vec<f64>)>,
    report: Option<Report>,
}

struct Budget<'a> {
    start: Instant,
    settings: &'a SqpSettings,
}

impl Budget<'_> {
    fn remaining(&self) -> Result<Option<Duration>, Error> {
        if self
            .settings
            .control
            .as_ref()
            .is_some_and(jkopt::Control::is_cancelled)
        {
            return Err(Error::Stopped(SqpStatus::Interrupted));
        }

        let left = self
            .settings
            .time_limit
            .map(|t| t.saturating_sub(self.start.elapsed()));

        if left.is_some_and(|t| t.is_zero()) {
            return Err(Error::Stopped(SqpStatus::TimeLimit));
        }
        Ok(left)
    }
}

fn assign(states: &[State], paths: &[Scenario], budget: &Budget<'_>) -> Result<Vec<usize>, Error> {
    let n = states.len();

    if n == 1 {
        return Ok(vec![0]);
    }

    let invalid = Error::Invalid("assignment");
    let size = n
        .checked_mul(n)
        .filter(|&s| s <= u32::MAX as usize / 2)
        .ok_or_else(|| invalid.clone())?;
    let mut costs = Vec::with_capacity(size);

    for agent in states {
        for j in 0..n {
            let cost = paths
                .iter()
                .map(|s| {
                    let d = difference(agent.position, s.positions[0][j]);
                    dot(d, d)
                })
                .fold(0., f64::max);
            costs.push(cost);
        }
    }

    let entries = (0..size).flat_map(|k| [(k / n, k, 1.), (n + k % n, k, 1.)]);
    let matrix = Csr::from_triplets(2 * n, size, entries).map_err(|_| invalid.clone())?;
    let rows = Bounds::equal_to(vec![1.; 2 * n]).map_err(|_| invalid.clone())?;
    let problem = jkopt::Problem::minimize(costs, matrix, rows, Bounds::nonnegative(size))
        .map_err(|_| invalid.clone())?;

    let solution = Solver::new_auto(
        &problem,
        Settings {
            precision: Precision::F64,
            tolerance: 1e-9,
            time_limit: budget.remaining()?,
            control: budget.settings.control.clone(),
            ..Settings::default()
        },
    )
    .map_err(|_| invalid)?
    .solve();

    if solution.status != Status::Optimal {
        return Err(Error::Assignment(solution.status));
    }

    let mut used = vec![false; n];
    let mut roles = Vec::with_capacity(n);

    for row in solution.x.chunks_exact(n) {
        let j = row
            .iter()
            .position(|&x| x > 0.5)
            .ok_or(Error::Assignment(Status::NumericalError))?;

        if used[j]
            || row
                .iter()
                .enumerate()
                .any(|(i, &x)| !x.is_finite() || (x - f64::from(i == j)).abs() > 1e-6)
        {
            return Err(Error::Assignment(Status::NumericalError));
        }
        used[j] = true;
        roles.push(j);
    }

    Ok(roles)
}

impl Controller {
    /// Set up a fleet. Link indices are checked against each observation.
    ///
    /// # Errors
    ///
    /// Rejects invalid intervals, limits, self-links and unreachable link ranges.
    pub fn new(model: Model, links: Vec<Link>) -> Result<Self, Error> {
        model.validate()?;

        if links.iter().any(|l| {
            l.agents[0] == l.agents[1] || !l.range.powi(2).is_finite() || l.range < model.separation
        }) {
            return Err(Error::Invalid("link"));
        }

        Ok(Self {
            model,
            links,
            method: Method::default(),
            shooting: Shooting::default(),
            warm: None,
            report: None,
        })
    }

    /// Choose a local optimizer. The default is SQP.
    #[must_use]
    pub fn with_method(mut self, method: Method) -> Self {
        self.method = method;
        self
    }

    /// Choose how to split the horizon. The default is single shooting.
    #[must_use]
    pub fn with_shooting(mut self, shooting: Shooting) -> Self {
        self.shooting = shooting;
        self
    }

    /// Latest optimizer diagnostics, including stopped solves.
    #[must_use]
    pub fn last_report(&self) -> Option<&Report> {
        self.report.as_ref()
    }

    /// Time-major thrust, turn and pitch rates for the next solve.
    #[must_use]
    pub fn warm_start(&self) -> Option<&[f64]> {
        self.warm.as_ref().map(|(_, x)| x.as_slice())
    }

    /// Forget the prior solve after a gap or change in agent order.
    pub fn reset(&mut self) {
        self.warm = None;
        self.report = None;
    }

    fn validate(&self, states: &[State], spheres: &[Sphere]) -> Result<(), Error> {
        if states.is_empty() || states.iter().any(|s| !s.valid(self.model)) {
            return Err(Error::Invalid("state"));
        }

        if self
            .links
            .iter()
            .any(|l| l.agents.iter().any(|&i| i >= states.len()))
            || spheres.iter().any(|s| {
                !s.center.iter().all(|v| v.is_finite())
                    || s.radius <= 0.
                    || !s.radius.powi(2).is_finite()
            })
        {
            return Err(Error::Invalid("geometry"));
        }
        self.check_interval(states, states, spheres)
    }

    /// Apply and independently check one joint command without changing the cache.
    ///
    /// # Errors
    ///
    /// Rejects malformed observations, invalid commands and trajectories that
    /// violate limits, link range or intersample separation.
    pub fn replay(
        &self,
        states: &[State],
        inputs: &[Input],
        spheres: &[Sphere],
    ) -> Result<Vec<State>, Error> {
        self.validate(states, spheres)?;
        self.advance(states, inputs, spheres)
    }

    fn advance(
        &self,
        states: &[State],
        inputs: &[Input],
        spheres: &[Sphere],
    ) -> Result<Vec<State>, Error> {
        if inputs.len() != states.len() {
            return Err(Error::Invalid("commands"));
        }

        let m = self.model;
        let mut next = Vec::with_capacity(states.len());

        for (&state, &u) in states.iter().zip(inputs) {
            if !(0. ..=m.max_thrust).contains(&u.thrust)
                || !(-m.max_turn..=m.max_turn).contains(&u.turn_rate)
                || !(-m.max_pitch_rate..=m.max_pitch_rate).contains(&u.pitch_rate)
            {
                return Err(Error::Unsafe);
            }
            next.push(m.advance(state, u));
        }

        self.check_interval(states, &next, spheres)?;

        Ok(next)
    }

    fn check_interval(
        &self,
        start: &[State],
        end: &[State],
        spheres: &[Sphere],
    ) -> Result<(), Error> {
        for (i, state) in end.iter().enumerate() {
            if !state.valid(self.model) {
                return Err(Error::Unsafe);
            }

            let a = start[i].position;
            let b = state.position;

            for j in 0..i {
                let p = difference(a, start[j].position);
                let q = difference(b, end[j].position);

                if !clear(p, q, self.model.separation) {
                    return Err(Error::Unsafe);
                }
            }

            for s in spheres {
                if !clear(difference(a, s.center), difference(b, s.center), s.radius) {
                    return Err(Error::Unsafe);
                }
            }
        }

        for link in &self.links {
            let [i, j] = link.agents;
            let [x, y, z] = difference(end[i].position, end[j].position);

            if x.hypot(y).hypot(z) > link.range {
                return Err(Error::Unsafe);
            }
        }
        Ok(())
    }

    /// Assign one role per agent, solve across the joint forecasts and check
    /// every physical chord. Only accepted controls seed the next call.
    ///
    /// # Errors
    ///
    /// An invalid observation or forecast, failed assignment, stopped solver,
    /// expired cooperative budget or failed replay discards the seed.
    pub fn step(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        settings: SqpSettings,
    ) -> Result<Plan, Error> {
        let budget = Budget {
            start: Instant::now(),
            settings: &settings,
        };

        let warm = self.warm.take();
        self.report = None;

        budget.remaining()?;

        self.validate(states, spheres)?;
        let n = states.len();
        let horizon = paths.first().map_or(0, |p| p.positions.len());

        if horizon == 0
            || paths.iter().any(|p| {
                p.positions.len() != horizon
                    || p.positions.iter().any(|frame| {
                        frame.len() != n || !frame.iter().flatten().all(|v| v.is_finite())
                    })
            })
        {
            return Err(Error::Invalid("forecast"));
        }

        let roles = assign(states, paths, &budget)?;
        let mut unique = Vec::new();
        let mut labels = Vec::with_capacity(paths.len());

        for path in paths {
            let index = unique.iter().position(|&p| p == path).unwrap_or_else(|| {
                unique.push(path);
                unique.len() - 1
            });
            labels.push(index);
        }

        let problem = shooting::Problem {
            model: self.model,
            states,
            paths: &unique,
            roles: &roles,
            spheres,
            links: &self.links,
        };

        let count = 3 * n * horizon;
        let cached = warm.filter(|(agents, x)| *agents == n && x.len() == count);
        let warm_started = cached.is_some();
        let seed = cached.map_or_else(|| vec![0.; count], |(_, x)| x);
        let result = problem.solve(
            seed,
            self.method,
            self.shooting,
            SqpSettings {
                time_limit: budget.remaining()?,
                ..settings.clone()
            },
        )?;
        let shifted = result.shifted_controls();
        let report = self.report.insert(result.report);
        report.active_scenarios = labels
            .iter()
            .enumerate()
            .filter_map(|(i, s)| report.active_scenarios.contains(s).then_some(i))
            .collect();
        budget.remaining()?;

        if report.status != SqpStatus::Converged {
            return Err(Error::Stopped(report.status));
        }

        if report.violation > settings.tolerance {
            return Err(Error::Unsafe);
        }

        let iterations = report.iterations;
        let mut steps = Vec::with_capacity(horizon);
        let mut previous = states;

        for frame in result.controls.chunks_exact(3 * n) {
            let inputs: Vec<_> = frame
                .as_chunks::<3>()
                .0
                .iter()
                .map(|&[thrust, turn_rate, pitch_rate]| Input {
                    thrust,
                    turn_rate,
                    pitch_rate,
                })
                .collect();
            let states = self.advance(previous, &inputs, spheres)?;
            steps.push(Step { inputs, states });
            previous = &steps.last().expect("a step was appended").states;
        }

        let (worst_scenario, loss) = paths
            .iter()
            .enumerate()
            .map(|(index, path)| {
                let mut cost = 0.;

                for (step, targets) in steps.iter().zip(&path.positions) {
                    for (s, &j) in step.states.iter().zip(&roles) {
                        let d = difference(s.position, targets[j]);
                        cost += dot(d, d);
                    }
                }
                (index, cost)
            })
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or(Error::Invalid("forecast"))?;

        let cost = loss + self.model.effort * result.controls.iter().map(|v| v * v).sum::<f64>();

        if !cost.is_finite() {
            return Err(Error::Unsafe);
        }

        budget.remaining()?;

        self.warm = Some((n, shifted));

        Ok(Plan {
            roles,
            steps,
            worst_scenario,
            cost,
            warm_started,
            iterations,
        })
    }
}

fn clear(a: [f64; 3], b: [f64; 3], radius: f64) -> bool {
    let v = difference(b, a);
    let scale = v.into_iter().map(f64::abs).fold(0., f64::max);

    if !scale.is_finite() {
        return false;
    }

    let t = if scale == 0. {
        0.
    } else {
        let direction = v.map(|x| x / scale);
        let start = a.map(|x| x / scale);
        (-dot(start, direction) / dot(direction, direction)).clamp(0., 1.)
    };

    let [x, y, z] = std::array::from_fn(|i| a[i] + t * v[i]);

    x.hypot(y).hypot(z) >= radius
}
