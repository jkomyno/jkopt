use std::time::{Duration, Instant};

use jkopt::trajectory::{Method, Report, Shooting};
use jkopt::{SqpSettings, SqpStatus, Status};

mod assignment;
pub mod distributed;
pub mod onboard;

use assignment::assign;

use crate::model::{difference, dot};
use crate::{Error, Input, Link, Model, State, Zone, shooting};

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

/// A distinct role or a hold objective for each agent.
#[derive(Clone, Debug, PartialEq)]
pub struct RectangularPlan {
    /// Zero-based role per agent. A holding agent has no role.
    pub roles: Vec<Option<usize>>,
    /// Commands and replayed states in agent order.
    pub steps: Vec<Step>,
    /// Original index of a worst forecast.
    pub worst_scenario: usize,
    /// Worst tracking loss plus squared displacement of idle agents and command effort.
    pub cost: f64,
    /// Whether this solve reused the shifted previous controls.
    pub warm_started: bool,
    /// Accepted optimizer updates.
    pub iterations: u64,
}

/// One prescribed pursuer trajectory. Every agent must clear every trajectory.
#[derive(Clone, Debug, PartialEq)]
pub struct Pursuer {
    /// Observed centre followed by one predicted centre per control interval.
    pub positions: Vec<[f64; 3]>,
    /// Positive miss distance, in metres.
    pub radius: f64,
}

impl Pursuer {
    pub(crate) fn valid_radius(radius: f64) -> bool {
        let squared = radius * radius;
        radius > 0. && squared.is_finite() && squared > 0.
    }

    pub(crate) fn valid(&self, horizon: usize) -> bool {
        self.positions.len() == horizon + 1
            && Self::valid_radius(self.radius)
            && self.positions.iter().flatten().all(|v| v.is_finite())
    }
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

#[derive(Clone, Copy, Default)]
struct Moving<'a> {
    pursuers: &'a [Pursuer],
    zones: &'a [Zone],
}

fn check_zones(zones: &[Zone], stage: usize, start: &[State], end: &[State]) -> Result<(), Error> {
    for zone in zones {
        for (a, b) in start.iter().zip(end) {
            let [x, y, _] = a.position;
            let [u, v, _] = b.position;
            zone.check_interval(stage, [x, y], [u, v])?;
        }
    }
    Ok(())
}

struct Budget<'a> {
    start: Instant,
    settings: &'a SqpSettings,
    trial_budget: Option<&'a mut dyn FnMut(u64) -> Duration>,
}

impl<'a> Budget<'a> {
    fn new(settings: &'a SqpSettings) -> Self {
        Self {
            start: Instant::now(),
            settings,
            trial_budget: None,
        }
    }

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

    /// Replay one command against spheres and a selected interval of
    /// vertical exclusion cylinders. Stage zero starts at observation time.
    ///
    /// # Errors
    ///
    /// As for [`Self::replay`]. Also rejects missing or invalid zone samples
    /// at this stage and any chord that enters a cylinder.
    pub fn replay_with_zones(
        &self,
        states: &[State],
        inputs: &[Input],
        spheres: &[Sphere],
        zones: &[Zone],
        stage: usize,
    ) -> Result<Vec<State>, Error> {
        let next = self.replay(states, inputs, spheres)?;
        check_zones(zones, stage, states, &next)?;
        Ok(next)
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
            let offset = difference(end[i].position, end[j].position);

            if !link.in_range(offset) {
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
        self.step_with_zones(states, paths, spheres, &[], settings)
    }

    /// Track one role per agent while avoiding moving vertical cylinders.
    /// Each [`Zone`] restricts horizontal motion at every altitude. Its
    /// samples include the observation and every forecast frame.
    ///
    /// ```
    /// use jkopt_flight::{Controller, Disc, Model, Scenario, State, Zone};
    /// let mut fleet = Controller::new(Model::default(), vec![])?;
    /// let zone = Zone { samples: [2.4, 2.].map(|x| Disc { center: [x, 0.], radius: 0.5 }).into() };
    /// let states = [State::default()];
    /// let paths = [Scenario { positions: vec![vec![[1., 0., 0.]]] }];
    /// let zones = [zone];
    /// let plan = fleet.step_with_zones(&states, &paths, &[], &zones, Default::default())?;
    /// let first = &plan.steps[0];
    /// assert_eq!(first.states, fleet.replay_with_zones(&states, &first.inputs, &[], &zones, 0)?);
    /// # Ok::<(), jkopt_flight::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::step`]. Also rejects malformed tracks and intersections
    /// with any zone at the observation or along a replayed chord.
    pub fn step_with_zones(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        zones: &[Zone],
        settings: SqpSettings,
    ) -> Result<Plan, Error> {
        let plan = self.plan(
            states,
            paths,
            spheres,
            Moving {
                zones,
                ..Moving::default()
            },
            Some(states.len()),
            Budget::new(&settings),
        )?;
        let roles = plan
            .roles
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(Error::Assignment(Status::NumericalError))?;

        Ok(Plan {
            roles,
            steps: plan.steps,
            worst_scenario: plan.worst_scenario,
            cost: plan.cost,
            warm_started: plan.warm_started,
            iterations: plan.iterations,
        })
    }

    /// Assign as many distinct roles as possible. Spare agents minimize
    /// displacement from this observation while obeying the same physical limits.
    ///
    /// ```
    /// use jkopt_flight::{Controller, Model, Scenario, State};
    /// let mut fleet = Controller::new(Model::default(), vec![])?;
    /// let states = [State::default(), State { position: [0., 4., 0.], ..State::default() }];
    /// let paths = [Scenario { positions: vec![vec![[1., 0., 0.]]] }];
    /// let plan = fleet.step_rectangular(&states, &paths, &[], Default::default())?;
    /// assert_eq!(plan.roles, [Some(0), None]);
    /// # Ok::<(), jkopt_flight::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::step`]. All forecast frames must have the same number
    /// of roles. Empty frames request a hold objective for the entire fleet.
    pub fn step_rectangular(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        settings: SqpSettings,
    ) -> Result<RectangularPlan, Error> {
        self.plan(
            states,
            paths,
            spheres,
            Moving::default(),
            None,
            Budget::new(&settings),
        )
    }

    /// Rectangular assignment with a swept miss-distance constraint for
    /// every supplied pursuer hypothesis. Recheck reactive motion at each tick.
    ///
    /// ```
    /// use jkopt_flight::{Controller, Model, Pursuer, Scenario, State};
    /// let mut fleet = Controller::new(Model::default(), vec![])?;
    /// let paths = [Scenario { positions: vec![vec![[1.9, 0., 0.]]] }];
    /// let track = Pursuer { radius: 0.75, positions: vec![[2.1, 0., 0.], [2., 0., 0.]] };
    /// let plan = fleet.step_avoiding(&[State::default()], &paths, &[], &[track], Default::default())?;
    /// assert!(plan.steps[0].states[0].position[0] <= 1.25);
    /// # Ok::<(), jkopt_flight::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::step_rectangular`]. Also rejects malformed tracks,
    /// initial overlaps and chords violating the physical miss distance.
    pub fn step_avoiding(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        pursuers: &[Pursuer],
        settings: SqpSettings,
    ) -> Result<RectangularPlan, Error> {
        self.plan(
            states,
            paths,
            spheres,
            Moving {
                pursuers,
                ..Moving::default()
            },
            None,
            Budget::new(&settings),
        )
    }

    fn replay_controls(
        &self,
        states: &[State],
        commands: &[f64],
        spheres: &[Sphere],
        moving: Moving<'_>,
    ) -> Result<Vec<Step>, Error> {
        let n = states.len();
        let Moving { pursuers, zones } = moving;
        let mut steps = Vec::with_capacity(commands.len() / (3 * n));
        let mut previous = states;

        for (k, frame) in commands.chunks_exact(3 * n).enumerate() {
            let inputs: Vec<_> = frame
                .as_chunks::<3>()
                .0
                .iter()
                .copied()
                .map(input)
                .collect();
            let states = self.advance(previous, &inputs, spheres)?;
            check_zones(zones, k, previous, &states)?;

            for p in pursuers {
                for (a, b) in previous.iter().zip(&states) {
                    if !clear(
                        difference(a.position, p.positions[k]),
                        difference(b.position, p.positions[k + 1]),
                        p.radius,
                    ) {
                        return Err(Error::Unsafe);
                    }
                }
            }

            steps.push(Step { inputs, states });
            previous = &steps.last().expect("a step was appended").states;
        }

        Ok(steps)
    }

    fn plan(
        &mut self,
        states: &[State],
        paths: &[Scenario],
        spheres: &[Sphere],
        moving: Moving<'_>,
        required_roles: Option<usize>,
        mut budget: Budget<'_>,
    ) -> Result<RectangularPlan, Error> {
        let settings = budget.settings;
        let warm = self.warm.take();
        self.report = None;

        budget.remaining()?;

        self.validate(states, spheres)?;
        let n = states.len();
        let horizon = validate_paths(paths, required_roles)?;
        let Moving { pursuers, zones } = moving;

        for zone in zones {
            zone.validate(horizon)?;

            for state in states {
                let [x, y, _] = state.position;
                zone.check_start([x, y])?;
            }
        }

        for p in pursuers {
            if !p.valid(horizon) {
                return Err(Error::Invalid("pursuer"));
            }
            for state in states {
                let d = difference(state.position, p.positions[0]);

                if !clear(d, d, p.radius) {
                    return Err(Error::Unsafe);
                }
            }
        }

        let roles = assign(self.model, states, paths, &budget)?;
        let (unique, labels) = deduplicate(paths);

        let problem = shooting::Problem {
            model: self.model,
            states,
            paths: &unique,
            roles: &roles,
            spheres,
            pursuers,
            zones,
            margin: settings.tolerance,
            links: &self.links,
        };

        let count = n
            .checked_mul(3)
            .and_then(|v| v.checked_mul(horizon))
            .filter(|&v| v <= u32::MAX as usize)
            .ok_or(Error::Invalid("horizon"))?;

        let cached = warm.filter(|(agents, x)| {
            *agents == n
                && x.len() == count
                && (zones.is_empty() || self.replay_controls(states, x, spheres, moving).is_ok())
        });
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
            budget.trial_budget.take(),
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
        let steps = self.replay_controls(states, &result.controls, spheres, moving)?;

        let (worst_scenario, cost) =
            score(self.model, states, paths, &roles, &steps, &result.controls)?;

        budget.remaining()?;

        self.warm = Some((n, shifted));

        Ok(RectangularPlan {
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
    jkopt::flight::clears_chord(a, b, radius, radius)
}

fn input([thrust, turn_rate, pitch_rate]: [f64; 3]) -> Input {
    Input {
        thrust,
        turn_rate,
        pitch_rate,
    }
}

fn validate_paths(paths: &[Scenario], required_roles: Option<usize>) -> Result<usize, Error> {
    let horizon = paths.first().map_or(0, |p| p.positions.len());

    let roles = paths
        .first()
        .and_then(|p| p.positions.first())
        .map_or(0, Vec::len);

    if horizon == 0
        || required_roles.is_some_and(|count| roles != count)
        || paths.iter().any(|p| {
            p.positions.len() != horizon
                || p.positions.iter().any(|frame| {
                    frame.len() != roles || !frame.iter().flatten().all(|v| v.is_finite())
                })
        })
    {
        return Err(Error::Invalid("forecast"));
    }

    Ok(horizon)
}

fn deduplicate(paths: &[Scenario]) -> (Vec<&Scenario>, Vec<usize>) {
    let mut unique = Vec::new();
    let mut labels = Vec::with_capacity(paths.len());

    for path in paths {
        let index = unique.iter().position(|&p| p == path).unwrap_or_else(|| {
            unique.push(path);
            unique.len() - 1
        });
        labels.push(index);
    }

    (unique, labels)
}

fn score(
    model: Model,
    states: &[State],
    paths: &[Scenario],
    roles: &[Option<usize>],
    steps: &[Step],
    controls: &[f64],
) -> Result<(usize, f64), Error> {
    let (worst_scenario, loss) = paths
        .iter()
        .enumerate()
        .map(|(index, path)| {
            let mut cost = 0.;

            for (step, targets) in steps.iter().zip(&path.positions) {
                for (i, (s, &role)) in step.states.iter().zip(roles).enumerate() {
                    let target = role.map_or(states[i].position, |j| targets[j]);
                    let d = difference(s.position, target);
                    cost += dot(d, d);
                }
            }

            (index, cost)
        })
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .ok_or(Error::Invalid("forecast"))?;

    let cost = loss + model.effort * controls.iter().map(|v| v * v).sum::<f64>();

    if !cost.is_finite() {
        return Err(Error::Unsafe);
    }

    Ok((worst_scenario, cost))
}
