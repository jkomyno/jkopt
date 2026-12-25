//! Plan coordinated, constant-altitude point-mass motion in a simulation.
//!
//! Positions use metres, time uses seconds and angles use radians.
//! The caller supplies state estimates at a fixed sampling interval.
//!
//! ```
//! use jkopt::flight::{Input, Model, State};
//! let model = Model { dt: 0.5, ..Model::default() };
//! let state = State { speed: 2., ..State::default() };
//! let next = model.advance(state, Input::default());
//! let estimate = model.estimate(state, next.position)?;
//! assert_eq!(estimate.speed, next.speed);
//! # Ok::<(), jkopt::flight::Error>(())
//! ```

mod shooting;
mod zone;

pub use zone::{Zone, clears_chord};

use std::fmt;
use std::num::NonZeroUsize;
use std::time::Duration;
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;
#[cfg(target_family = "wasm")]
use web_time::Instant;

use crate::trajectory::{Adaptation, Method, Report, Shooting};
use crate::{
    Bounds, Csr, Precision, Settings, Solver, SqpError, SqpGlobalization, SqpSettings, SqpStatus,
    Status,
};

/// Planar state at a sampling instant. Heading is counterclockwise from the x axis.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    /// Cartesian position.
    pub position: [f64; 2],
    /// Forward speed in metres per second.
    pub speed: f64,
    /// Direction of travel in radians.
    pub heading: f64,
}

/// Command held for one interval.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Input {
    /// Forward thrust per unit mass in metres per second squared.
    pub thrust: f64,
    /// Signed angular velocity in radians per second.
    pub turn_rate: f64,
}

/// Shared dynamics, limits and objective weights for a fleet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Model {
    /// Positive sample interval.
    pub dt: f64,
    /// Nonnegative quadratic drag coefficient in inverse metres.
    pub drag: f64,
    /// Upper bound on nonnegative thrust per unit mass.
    pub max_thrust: f64,
    /// Maximum absolute turn rate.
    pub max_turn: f64,
    /// Upper bound on nonnegative speed.
    pub max_speed: f64,
    /// Minimum distance between agents throughout each interval.
    pub separation: f64,
    /// Nonnegative weight on the sum of squared control components.
    pub effort: f64,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            dt: 1.,
            drag: 0.,
            max_thrust: 2.,
            max_turn: 1.,
            max_speed: 10.,
            separation: 1.,
            effort: 0.1,
        }
    }
}

/// A rejected update never contains a command.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// Invalid dimensions, graph, limits or observed data.
    Invalid(&'static str),
    /// The initial state or replay violated a physical constraint.
    Unsafe,
    /// The LP failed to return an optimal permutation.
    Assignment(Status),
    /// The nonlinear model could not be evaluated.
    Solver(SqpError),
    /// The optimizer stopped without convergence, including timeouts and cancellation.
    Stopped(SqpStatus),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(field) => write!(f, "invalid flight {field}"),
            Self::Unsafe => f.write_str("flight constraints violated"),
            Self::Assignment(status) => write!(f, "role assignment failed ({status:?})"),
            Self::Solver(error) => error.fmt(f),
            Self::Stopped(status) => write!(f, "flight planning stopped ({status:?})"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Solver(error) => Some(error),
            _ => None,
        }
    }
}

fn difference(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

impl Model {
    /// Estimate speed and heading from consecutive positions one sample apart.
    /// A stationary sample retains the previous heading.
    ///
    /// # Errors
    ///
    /// Rejects invalid sample intervals and nonfinite measurements or estimates.
    pub fn estimate(&self, previous: State, position: [f64; 2]) -> Result<State, Error> {
        let [dx, dy] = difference(position, previous.position);
        let speed = dx.hypot(dy) / self.dt;

        let heading = if speed == 0. {
            previous.heading
        } else {
            dy.atan2(dx)
        };

        if !self.dt.is_finite() || self.dt <= 0. || !speed.is_finite() || !heading.is_finite() {
            return Err(Error::Invalid("measurement"));
        }

        Ok(State {
            position,
            speed,
            heading,
        })
    }
}

/// Joint forecast for all moving roles under one evader strategy.
#[derive(Clone, Debug, PartialEq)]
pub struct Scenario {
    /// Future positions indexed by step, then role. Step zero is one interval ahead.
    pub positions: Vec<Vec<[f64; 2]>>,
}

/// Required undirected communication edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Link {
    /// Distinct zero-based agent indices.
    pub agents: [usize; 2],
    /// Maximum distance in metres.
    pub range: f64,
}

impl Link {
    /// Check the offset between two positions, allowing equality at the range.
    /// Invalid ranges, nonfinite offsets and empty coordinates return false.
    ///
    /// ```
    /// use jkopt::flight::Link;
    /// let link = Link { agents: [0, 1], range: 7. };
    /// assert!(link.in_range([2., 6., 3.]));
    /// assert!(!link.in_range([2., 6., 4.]));
    /// ```
    #[must_use]
    pub fn in_range<const N: usize>(&self, offset: [f64; N]) -> bool {
        zone::compare_radius(offset, self.range).is_some_and(std::cmp::Ordering::is_le)
    }
}

/// Stationary exclusion zone with clearance already included in its radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Disc {
    /// Cartesian centre.
    pub center: [f64; 2],
    /// Positive radius for stationary obstacles. A [`Zone`] also accepts zero.
    pub radius: f64,
}

/// Commands and resulting states in the caller's agent order.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    /// Commands for this interval.
    pub inputs: Vec<Input>,
    /// States at the end of the interval.
    pub states: Vec<State>,
}

/// Replayed local solution for one observation.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// Zero-based role selected for each agent.
    pub roles: Vec<usize>,
    /// Nonempty trajectory. Apply only the first interval before the next observation.
    pub steps: Vec<Step>,
    /// Index of a scenario attaining the largest tracking cost.
    pub worst_scenario: usize,
    /// Recomputed worst-case tracking cost plus effort.
    pub cost: f64,
    /// Whether the solver used commands from the previous plan.
    /// See [`Controller::last_seed`] for the selected sequence.
    pub warm_started: bool,
    /// Accepted optimization steps.
    pub iterations: u64,
}

/// How to start the next solve when a plan is available for the same fleet and horizon.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SeedPolicy {
    /// Drop the first command and repeat the last. Start cold if a moving
    /// zone is present and the shifted plan fails replay.
    #[default]
    Shifted,
    /// Compare a cold start, the shifted commands and the previous commands
    /// against the current observation, roles and forecasts. Each distinct
    /// candidate costs one rollout under the same time limit. Idle turns
    /// count each distinct forecast once, including on the first call.
    ///
    /// Keep safe candidates within the solver tolerance of the smallest
    /// maximum row violation. Choose the lowest objective plus the sum of
    /// absolute row violations. If none are safe, start cold and let the
    /// solver try to restore feasibility.
    Gated,
}

/// Origin of the commands used to start the latest solve.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeedSource {
    /// Zero controls with an initial bearing guess for idle agents.
    Cold,
    /// The previous plan shifted by one interval, holding the final command.
    Shifted,
    /// The previous plan starting at its first interval.
    Previous,
}

#[derive(Debug)]
struct Cache {
    agents: usize,
    // Repeat the final frame so both candidate sequences are contiguous.
    controls: Vec<f64>,
}

impl Cache {
    fn new(agents: usize, mut controls: Vec<f64>) -> Self {
        controls.extend_from_within(controls.len() - 2 * agents..);
        Self { agents, controls }
    }

    fn shifted(&self) -> &[f64] {
        &self.controls[2 * self.agents..]
    }

    fn previous(&self) -> &[f64] {
        &self.controls[..self.controls.len() - 2 * self.agents]
    }
}

#[derive(Clone, Copy, Debug)]
enum ShootingPolicy {
    Fixed(Shooting),
    Adaptive(NonZeroUsize),
}

#[derive(Debug)]
struct Diagnostics {
    report: Report,
    seed: SeedSource,
    adaptation: Option<Adaptation>,
}

/// Receding-horizon controller for a fixed agent order.
///
/// The assignment LP minimizes the sum of worst first-step squared distances.
/// For those roles, the controller minimizes the largest total squared tracking error
/// across the supplied joint forecasts plus weighted control effort.
/// This is a local solve of a finite open-loop game. Each interval uses a
/// straight chord for collision checks. Conservative rows may exclude turns.
///
/// ```
/// use jkopt::{SqpSettings, flight::{Controller, Model, Scenario, State}};
/// let mut mpc = Controller::new(Model::default(), vec![])?;
/// let paths = [0., 2.].map(|x| Scenario { positions: vec![vec![[x, 0.]]] });
/// let plan = mpc.step(&[State::default()], &paths, &[], SqpSettings::default())?;
/// assert!((plan.steps[0].inputs[0].thrust - 1.).abs() < 1e-5);
/// # Ok::<(), jkopt::flight::Error>(())
/// ```
#[derive(Debug)]
pub struct Controller {
    model: Model,
    links: Vec<Link>,
    warm: Option<Cache>,
    last: Option<Diagnostics>,
    method: Method,
    globalization: SqpGlobalization,
    shooting: ShootingPolicy,
    seed_policy: SeedPolicy,
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn finite(p: [f64; 2]) -> bool {
    p.into_iter().all(f64::is_finite)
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
            .is_some_and(crate::Control::is_cancelled)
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
    let problem = crate::Problem::minimize(costs, matrix, rows, Bounds::nonnegative(size))
        .map_err(|_| invalid.clone())?;

    let settings = Settings {
        precision: Precision::F64,
        tolerance: 1e-9,
        time_limit: budget.remaining()?,
        control: budget.settings.control.clone(),
        ..Settings::default()
    };
    let solution = Solver::new_auto(&problem, settings)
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
    /// Configure fixed dynamics and connectivity. Agent indices are checked at each update.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or negative parameters, zero sample intervals, self-links
    /// and ranges smaller than the required separation.
    pub fn new(model: Model, links: Vec<Link>) -> Result<Self, Error> {
        if model.dt <= 0.
            || !model.separation.powi(2).is_finite()
            || [
                model.dt,
                model.drag,
                model.max_speed,
                model.max_thrust,
                model.max_turn,
                model.separation,
                model.effort,
            ]
            .iter()
            .any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(Error::Invalid("model"));
        }

        if links.iter().any(|e| {
            e.agents[0] == e.agents[1] || !e.range.powi(2).is_finite() || e.range < model.separation
        }) {
            return Err(Error::Invalid("link"));
        }
        Ok(Self {
            model,
            links,
            warm: None,
            method: Method::default(),
            globalization: SqpGlobalization::default(),
            shooting: ShootingPolicy::Fixed(Shooting::default()),
            seed_policy: SeedPolicy::default(),
            last: None,
        })
    }

    /// Choose a local optimizer. The default is SQP.
    #[must_use]
    pub fn with_method(mut self, method: Method) -> Self {
        self.method = method;
        self
    }

    /// Apply a step acceptance rule to each local solve. The default is
    /// [`SqpGlobalization::Merit`]. Assignment and final replay are unchanged.
    ///
    /// ```
    /// use jkopt::{SqpGlobalization, flight::{Controller, Model}};
    /// let controller = Controller::new(Model::default(), vec![])?
    ///     .with_globalization(SqpGlobalization::Funnel);
    /// assert!(controller.last_report().is_none());
    /// # Ok::<(),jkopt::flight::Error>(())
    /// ```
    #[must_use]
    pub fn with_globalization(mut self, globalization: SqpGlobalization) -> Self {
        self.globalization = globalization;
        self
    }

    /// Choose a fixed split and disable adaptation. The default is single shooting.
    #[must_use]
    pub fn with_shooting(mut self, shooting: Shooting) -> Self {
        self.shooting = ShootingPolicy::Fixed(shooting);
        self
    }

    /// Start with multiple shooting every `span` intervals and allow
    /// [adaptive shooting](crate::trajectory::Trajectory::solve_adaptive).
    ///
    /// ```
    /// use jkopt::flight::{Controller, Model, Scenario, SeedPolicy, SeedSource, State};
    /// use std::num::NonZeroUsize;
    /// let mut fleet = Controller::new(Model::default(), vec![])?
    ///     .with_seed_policy(SeedPolicy::Gated)
    ///     .with_adaptive_shooting(NonZeroUsize::MIN);
    /// let paths = [Scenario { positions: vec![vec![[0., 0.]]; 2] }];
    /// fleet.step(&[State::default()], &paths, &[], Default::default())?;
    /// assert_eq!(fleet.last_seed(), Some(SeedSource::Cold));
    /// assert!(fleet.last_adaptation().is_some());
    /// # Ok::<(), jkopt::flight::Error>(())
    /// ```
    #[must_use]
    pub fn with_adaptive_shooting(mut self, span: NonZeroUsize) -> Self {
        self.shooting = ShootingPolicy::Adaptive(span);
        self
    }

    /// Choose how to reuse accepted commands. The default is [`SeedPolicy::Shifted`].
    #[must_use]
    pub fn with_seed_policy(mut self, policy: SeedPolicy) -> Self {
        self.seed_policy = policy;
        self
    }

    /// Diagnostics from the latest call, if it reached a solver result.
    #[must_use]
    pub fn last_report(&self) -> Option<&Report> {
        self.last.as_ref().map(|last| &last.report)
    }

    /// Selected seed for the latest call, if it reached a solver result.
    #[must_use]
    pub fn last_seed(&self) -> Option<SeedSource> {
        self.last.as_ref().map(|last| last.seed)
    }

    /// Adaptation diagnostics for the latest call, if it reached an adaptive solver result.
    #[must_use]
    pub fn last_adaptation(&self) -> Option<&Adaptation> {
        self.last.as_ref()?.adaptation.as_ref()
    }

    /// Shifted time-major thrust and turn pairs in agent order.
    /// [`SeedPolicy::Gated`] may choose another sequence for the next solve.
    #[must_use]
    pub fn warm_start(&self) -> Option<&[f64]> {
        self.warm.as_ref().map(Cache::shifted)
    }

    /// Clear cached controls and diagnostics, for example after reordering agents.
    pub fn reset(&mut self) {
        self.warm = None;
        self.last = None;
    }

    /// Assign roles, optimize shared commands across scenarios and replay the trajectory.
    ///
    /// Supply one role per agent, the same horizon in every scenario and fresh
    /// states in stable order. Call [`Self::reset`] after changing identities.
    /// A success shifts commands left one interval and repeats the last frame.
    /// A different horizon or agent count starts cold. Roles are reassigned on
    /// every call and forecasts may change order, content or count. Only controls
    /// carry over. Idle agents with an all-zero seed get a fresh bearing guess.
    /// The wall-clock limit covers this call cooperatively. A late check rejects
    /// the result, but cannot preempt a callback or guarantee a return time.
    ///
    /// # Errors
    ///
    /// Rejects invalid observations, unsafe trajectories, failed assignment,
    /// cancellation, expired budgets and unconverged local solutions. An error
    /// discards the warm start. The caller owns any fallback policy.
    pub fn step(
        &mut self,
        states: &[State],
        scenarios: &[Scenario],
        discs: &[Disc],
        settings: SqpSettings,
    ) -> Result<Plan, Error> {
        self.step_with_zones(states, scenarios, discs, &[], settings)
    }

    /// As [`Self::step`], with additional moving or growing exclusion discs.
    /// Each track starts at the observation and continues through every
    /// forecast frame. Centres and radii interpolate linearly.
    ///
    /// ```
    /// use jkopt::flight::{Controller, Disc, Model, Scenario, State, Zone};
    /// let mut fleet = Controller::new(Model::default(), vec![])?;
    /// let zone = Zone { samples: [2.4, 2.].map(|x| Disc { center: [x, 0.], radius: 0.5 }).into() };
    /// let paths = [Scenario { positions: vec![vec![[1., 0.]]] }];
    /// let plan = fleet.step_with_zones(&[State::default()], &paths, &[], &[zone], Default::default())?;
    /// assert!(plan.steps[0].states[0].position[0] <= 1.5);
    /// # Ok::<(), jkopt::flight::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::step`]. Also rejects malformed tracks and any replay
    /// that enters an interpolated disc between samples.
    pub fn step_with_zones(
        &mut self,
        states: &[State],
        scenarios: &[Scenario],
        discs: &[Disc],
        zones: &[Zone],
        settings: SqpSettings,
    ) -> Result<Plan, Error> {
        let budget = Budget {
            start: Instant::now(),
            settings: &settings,
        };

        let warm = self.warm.take();
        self.last = None;

        budget.remaining()?;

        let n = states.len();
        let horizon = scenarios.first().map_or(0, |s| s.positions.len());

        if n == 0
            || horizon == 0
            || scenarios.iter().any(|s| {
                s.positions.len() != horizon
                    || s.positions
                        .iter()
                        .any(|frame| frame.len() != n || !frame.iter().copied().all(finite))
            })
        {
            return Err(Error::Invalid("forecast"));
        }

        if states.iter().any(|s| {
            !finite(s.position)
                || !s.heading.is_finite()
                || !(0. ..=self.model.max_speed).contains(&s.speed)
        }) {
            return Err(Error::Invalid("state"));
        }

        if discs
            .iter()
            .any(|d| !finite(d.center) || d.radius <= 0. || !d.radius.powi(2).is_finite())
            || self
                .links
                .iter()
                .any(|e| e.agents.into_iter().any(|i| i >= n))
        {
            return Err(Error::Invalid("geometry"));
        }

        for zone in zones {
            zone.validate(horizon)?;
        }

        let roles = assign(states, scenarios, &budget)?;

        // Coincident forecasts give identical active epigraph gradients.
        // Solve once per distinct path and retain the original labels for diagnostics.
        let mut unique: Vec<usize> = Vec::new();

        for (i, path) in scenarios.iter().enumerate() {
            if !unique.iter().any(|&j| scenarios[j] == *path) {
                unique.push(i);
            }
        }

        let problem = shooting::Problem {
            unique: &unique,
            model: self.model,
            // A tight link and separation bound can share the same distance.
            margin: self
                .links
                .iter()
                .map(|link| (link.range.powi(2) - self.model.separation.powi(2)) / 2.)
                .fold(settings.tolerance, f64::min),
            states,
            scenarios,
            discs,
            zones,
            links: &self.links,
            roles: &roles,
        };

        let cached = warm
            .as_ref()
            .filter(|cache| cache.agents == n && cache.shifted().len() == 2 * n * horizon);

        let (controls, diagnostics) = problem.solve(
            cached,
            self.seed_policy,
            self.method,
            self.globalization,
            self.shooting,
            &budget,
        )?;
        let warm_started = diagnostics.seed != SeedSource::Cold;
        let report = &mut self.last.insert(diagnostics).report;

        if unique.len() != scenarios.len() {
            report.active_scenarios = scenarios
                .iter()
                .enumerate()
                .filter_map(|(i, path)| {
                    report
                        .active_scenarios
                        .iter()
                        .any(|&s| scenarios[unique[s]] == *path)
                        .then_some(i)
                })
                .collect();
        }

        budget.remaining()?;

        if report.status != SqpStatus::Converged {
            return Err(Error::Stopped(report.status));
        }

        if report.violation > settings.tolerance {
            return Err(Error::Unsafe);
        }

        let plan = problem.plan(&controls, report.iterations, warm_started)?;
        let next = Cache::new(n, controls);

        budget.remaining()?;

        self.warm = Some(next);

        Ok(plan)
    }
}
