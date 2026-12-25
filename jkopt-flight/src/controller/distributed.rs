//! Per-agent sequential convex programming with a shared consensus step.
//!
//! The single-process simulation runs the agents in order. A coordinator
//! assigns distinct roles, handles the maximum over joint forecasts and
//! checks the physical plan before releasing any commands.
//!
//! ```
//! use jkopt_flight::{Model, Scenario, State, distributed::Planner};
//! let mut fleet = Planner::new(Model::default(), vec![], Default::default())?;
//! let paths = [Scenario { positions: vec![vec![[1., 0., 0.]]] }];
//! let plan = fleet.step(&[State::default()], &paths, &[], Default::default())?;
//! assert!((plan.steps[0].inputs[0].thrust - 1. / 1.1).abs() < 1e-5);
//! assert!(fleet.last_report().solves > fleet.last_report().sessions);
//! # Ok::<(), jkopt_flight::Error>(())
//! ```

mod linear;
mod local;
mod projection;

use jkopt::{SqpSettings, SqpStatus, Status};

use super::{
    Budget, Controller, Error, Link, Model, Plan, Scenario, Sphere, State, Step, assign,
    deduplicate, difference, dot, input, score, validate_paths,
};
use crate::shooting::Problem;
use local::Agent;
use projection::Projection;

// Maximum change per control coordinate in one linearization.
const TRUST_RADIUS: f64 = 0.25;

/// Scaled ADMM settings for each fixed linearization.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Positive penalty on differences between local and coordinated changes.
    pub penalty: f64,
    /// Maximum rounds per linearization, each solving one QP per agent.
    pub round_limit: u64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            penalty: 1.,
            round_limit: 256,
        }
    }
}

/// Work done on the latest call, including incomplete solves.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Report {
    /// Distinct forecasts after removing duplicates.
    pub scenarios: usize,
    /// Number of outer linearizations started.
    pub outer: u64,
    /// ADMM rounds started across all linearizations.
    pub rounds: u64,
    /// Agent QP sessions constructed.
    pub sessions: u64,
    /// Calls to those sessions.
    pub solves: u64,
    /// Total iterations reported by local QP solvers.
    pub local_iterations: u64,
    /// Sweeps in completed coordinator projections.
    pub sweeps: u64,
    /// Maximum local disagreement at the last completed round.
    pub primal: f64,
    /// Stationarity error from changing the consensus and proximal centres.
    pub dual: f64,
    /// Largest absolute control change proposed by the last converged subproblem.
    pub step: f64,
}

/// Replanning session with stable agent order and single shooting.
#[derive(Debug)]
pub struct Planner {
    fleet: Controller,
    options: Options,
    report: Report,
}

impl Planner {
    /// Create a CPU planner. The initial command sequence is zero except for
    /// steering from rest toward the assigned references.
    ///
    /// # Errors
    ///
    /// Rejects invalid model parameters or links and nonpositive or nonfinite
    /// penalties. A zero round limit permits no ADMM work.
    pub fn new(model: Model, links: Vec<Link>, options: Options) -> Result<Self, Error> {
        if !options.penalty.is_finite() || options.penalty <= 0. {
            return Err(Error::Invalid("consensus penalty"));
        }
        Ok(Self {
            fleet: Controller::new(model, links)?,
            options,
            report: Report::default(),
        })
    }

    /// Discard warm controls and diagnostics after a gap or change in agent order.
    pub fn reset(&mut self) {
        self.fleet.reset();
        self.report = Report::default();
    }

    /// Diagnostics from the latest update, including stops before acceptance.
    #[must_use]
    pub fn last_report(&self) -> &Report {
        &self.report
    }

    /// Solve with one role per agent. Each outer linearization builds new
    /// sessions. A shifted plan from the previous successful call can seed
    /// the first one. Each accepted update passes centralized chord replay.
    ///
    /// `iteration_limit` caps linearizations. The absolute `tolerance` limits
    /// the final control change and sets the more stringent inner thresholds.
    /// `step_tolerance` limits backtracking by setting the smallest step
    /// fraction to try. The time limit is cooperative.
    ///
    /// The method rejects excessive workspace sizes and forecast counts
    /// before assignment. This local method can fail even on a
    /// feasible instance if the current linearization leaves no usable step.
    ///
    /// # Errors
    ///
    /// Returns an error on malformed input, failed assignment, an exhausted
    /// budget, unfinished consensus, failed local solve or unsafe replay.
    /// Errors discard the warm start.
    pub fn step(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        settings: SqpSettings,
    ) -> Result<Plan, Error> {
        let budget = Budget::new(&settings);
        let warm = self.fleet.warm.take();
        self.report = Report::default();

        budget.remaining()?;

        let n = states.len();

        if n == 0 {
            return Err(Error::Invalid("state"));
        }

        let h = paths.first().map_or(0, |p| p.positions.len());
        let count = n
            .checked_mul(h)
            .and_then(|v| v.checked_mul(3))
            .ok_or(Error::Invalid("horizon"))?;

        if ![settings.tolerance, settings.step_tolerance]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return Err(Error::Invalid("distributed tolerance"));
        }

        // Bound sensitivity storage, then the worst-case work of assignment
        // and pairwise forecast comparison before scanning any geometry.
        let objects = n
            .saturating_add(spheres.len())
            .saturating_add(self.fleet.links.len());

        let forecasts = count.saturating_mul(paths.len());

        if h == 0
            || [count, h, objects]
                .into_iter()
                .try_fold(1, usize::checked_mul)
                .is_none_or(|v| v > 2_000_000)
            || forecasts > 2_000_000
            || forecasts.saturating_mul(paths.len().max(n)) > 64_000_000
        {
            return Err(Error::Invalid("distributed dimensions"));
        }

        validate_paths(paths, Some(n))?;

        self.fleet.validate(states, spheres)?;

        budget.remaining()?;

        let model = self.fleet.model;
        let assigned = assign(model, states, paths, &budget);
        budget.remaining()?;

        let roles = assigned?;

        let (unique, _) = deduplicate(paths);
        self.report.scenarios = unique.len();
        let problem = Problem {
            model,
            states,
            roles: &roles,
            paths: &unique,
            spheres,
            pursuers: &[],
            zones: &[],
            // The loss is summed over agents. Share the numerical clearance
            // allowance so it does not grow with the number of binding pairs.
            margin: settings.tolerance / n as f64,
            links: &self.fleet.links,
        };
        let seed = warm.filter(|(agents, u)| *agents == n && u.len() == count);
        let warm_started = seed.is_some();
        let mut commands = seed.map_or_else(|| vec![0.; count], |(_, u)| u);
        problem.seed_idle_turns(&mut commands);
        let task = Task {
            fleet: &self.fleet,
            problem,
            paths,
        };
        let (plan, iterations) =
            task.solve(&mut commands, self.options, &budget, &mut self.report)?;

        let roles = roles
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(Error::Assignment(Status::NumericalError))?;

        commands.copy_within(3 * n.., 0);

        budget.remaining()?;

        self.fleet.warm = Some((n, commands));

        Ok(Plan {
            roles,
            steps: plan.steps,
            worst_scenario: plan.worst,
            cost: plan.cost,
            warm_started,
            iterations,
        })
    }
}

struct Task<'a> {
    fleet: &'a Controller,
    problem: Problem<'a>,
    paths: &'a [Scenario],
}

struct Replay {
    steps: Vec<Step>,
    worst: usize,
    cost: f64,
}

impl Task<'_> {
    fn replay(&self, commands: &[f64]) -> Result<Replay, Error> {
        let p = &self.problem;
        let n = p.states.len();
        let mut steps = Vec::with_capacity(commands.len() / (3 * n));
        let mut previous = p.states;

        for frame in commands.chunks_exact(3 * n) {
            let inputs: Vec<_> = frame
                .as_chunks::<3>()
                .0
                .iter()
                .copied()
                .map(input)
                .collect();
            let states = self.fleet.advance(previous, &inputs, p.spheres)?;
            check_bernstein(previous, &states, p.model.separation, p.spheres)?;
            steps.push(Step { inputs, states });
            previous = &steps.last().expect("just pushed a step").states;
        }

        let (worst, cost) = score(p.model, p.states, self.paths, p.roles, &steps, commands)?;
        Ok(Replay { steps, worst, cost })
    }

    fn solve(
        &self,
        commands: &mut Vec<f64>,
        options: Options,
        budget: &Budget<'_>,
        report: &mut Report,
    ) -> Result<(Replay, u64), Error> {
        let settings = budget.settings;
        let mut accepted = self.replay(commands).ok();
        let mut trial = commands.clone();
        let n = self.problem.states.len();

        for iteration in 0..settings.iteration_limit {
            budget.remaining()?;

            report.outer += 1;
            let (agents, projection) =
                linear::build(&self.problem, commands, options.penalty, budget, report)?;
            let change = consensus(agents, projection, commands.len(), options, budget, report)?;
            let width = commands.len() / n;
            report.step = change.iter().copied().map(f64::abs).fold(0., f64::max);
            let small = report.step <= settings.tolerance;

            let mut scale = 1.;

            loop {
                budget.remaining()?;

                for (j, u) in trial.iter_mut().enumerate() {
                    let agent = j / 3 % n;
                    let k = j / (3 * n);
                    *u = commands[j] + scale * change[agent * width + 3 * k + j % 3];
                }

                if let Ok(plan) = self.replay(&trial)
                    && accepted.as_ref().is_none_or(|p| plan.cost < p.cost)
                {
                    std::mem::swap(commands, &mut trial);

                    if small
                        && accepted
                            .as_ref()
                            .is_some_and(|p| p.cost - plan.cost <= settings.tolerance)
                    {
                        return Ok((plan, iteration + 1));
                    }
                    accepted = Some(plan);
                    break;
                }

                if small && let Some(plan) = accepted.take() {
                    return Ok((plan, iteration));
                }

                scale *= 0.5;

                if scale <= settings.step_tolerance {
                    return Err(if accepted.is_none() {
                        Error::Unsafe
                    } else {
                        Error::Stopped(SqpStatus::LineSearchFailed)
                    });
                }
            }
        }

        Err(Error::Stopped(SqpStatus::IterationLimit))
    }
}

fn check_bernstein(
    start: &[State],
    end: &[State],
    separation: f64,
    spheres: &[Sphere],
) -> Result<(), Error> {
    let clear = |a, b, r: f64| {
        let squared = r * r;
        [dot(a, a), dot(a, b), dot(b, b)]
            .into_iter()
            .all(|v| v.is_finite() && v >= squared)
    };

    for (i, s) in start.iter().enumerate() {
        let a = s.position;
        let b = end[i].position;

        if separation > 0. {
            for j in 0..i {
                if !clear(
                    difference(a, start[j].position),
                    difference(b, end[j].position),
                    separation,
                ) {
                    return Err(Error::Unsafe);
                }
            }
        }

        for sphere in spheres {
            if !clear(
                difference(a, sphere.center),
                difference(b, sphere.center),
                sphere.radius,
            ) {
                return Err(Error::Unsafe);
            }
        }
    }
    Ok(())
}

fn consensus(
    mut agents: Vec<Agent>,
    mut projection: Projection,
    size: usize,
    options: Options,
    budget: &Budget<'_>,
    report: &mut Report,
) -> Result<Vec<f64>, Error> {
    let n = agents.len();
    let width = size / n;
    let rho = options.penalty;
    let tolerance = budget.settings.tolerance * 0.02 / n as f64;

    let mut x = vec![0.; size];
    let mut z = x.clone();
    let mut y = x.clone();
    let mut next = x.clone();

    if options.round_limit > 0 && projection.has_rows() {
        // A shared face close to a local box face can leave a tiny, constant
        // disagreement for many rounds. Estimate its price at zero change.
        for (v, g) in y
            .iter_mut()
            .zip(agents.iter().flat_map(|agent| &agent.gradient))
        {
            *v = -g / rho;
        }
        next.copy_from_slice(&y);
        report.sweeps += projection.project(&mut next, rho, tolerance * 0.25, budget)?;

        for (v, p) in y.iter_mut().zip(&next) {
            *v -= p;
        }
    }

    for _ in 0..options.round_limit {
        budget.remaining()?;

        report.rounds += 1;
        let mut proximal = 0_f64;

        for (i, agent) in agents.iter_mut().enumerate() {
            budget.remaining()?;

            let at = i * width..(i + 1) * width;
            let error = agent.update(&mut x[at.clone()], &z[at.clone()], &y[at], budget, report)?;
            proximal = proximal.max(error);
        }

        for ((target, a), b) in next.iter_mut().zip(&x).zip(&y) {
            *target = a + b;
        }

        report.sweeps += projection.project(&mut next, rho, tolerance * 0.25, budget)?;
        let mut primal = 0_f64;
        let mut dual = 0_f64;

        for j in 0..size {
            let mismatch = x[j] - next[j];
            y[j] += mismatch;
            primal = primal.max(mismatch.abs());
            dual = dual.max(rho * (next[j] - z[j]).abs());
        }

        std::mem::swap(&mut z, &mut next);
        report.primal = primal;
        report.dual = dual + proximal;

        let step = x.iter().copied().map(f64::abs).fold(0., f64::max);
        let accuracy = 0.02 * budget.settings.tolerance.max(step);

        if primal <= tolerance && report.dual <= accuracy {
            return Ok(x);
        }
    }
    Err(Error::Stopped(SqpStatus::SubproblemFailed(
        Status::IterationLimit,
    )))
}
