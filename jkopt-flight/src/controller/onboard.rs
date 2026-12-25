//! CPU replanning with an outer attempt cap and a checked command in reserve.
//!
//! The clock reports time left in this tick. A successful solve replaces the
//! unused commands. On failure each tick consumes one of those commands after
//! replay from the current observation. Coasting is the last option.
//!
//! ```
//! use jkopt_flight::{Model, Scenario, State, onboard::*};
//! use std::time::Duration;
//!
//! let policy = Policy {
//!     max_age: Duration::from_millis(50),
//!     min_quality: 0.9,
//!     reserve: Duration::from_millis(1),
//!     attempt_limit: 8,
//! };
//! let mut session = Onboard::new(Model::default(), vec![], policy)?;
//! let paths = [Scenario { positions: vec![vec![[0., 0., 0.]]; 2] }];
//! let reading = Observation { states: &[State::default()], age: Duration::ZERO, quality: 1. };
//! let result = session.tick(reading, &paths, &[], || Duration::from_secs(1));
//! assert!(matches!(result.selection, Selection::Fresh(_)));
//! let next = session.tick(reading, &paths, &[], || Duration::ZERO);
//! assert!(matches!(next.selection, Selection::Previous(_)));
//! # Ok::<(), jkopt_flight::Error>(())
//! ```

use std::time::{Duration, Instant};

use jkopt::trajectory::Method;
use jkopt::{Device, SqpSettings, SqpStatus, Status};

use super::{Budget, Controller, Error, Input, Link, Model, Scenario, Sphere, State, Step};

/// Sensor and computing limits for a fixed-period simulation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Policy {
    /// Oldest acceptable observation at the start of the tick.
    pub max_age: Duration,
    /// Lowest acceptable quality in the closed interval from zero to one.
    pub min_quality: f64,
    /// Time to keep free at the end of one model interval. At or below
    /// this much time left, skip planning and use a checked fallback.
    pub reserve: Duration,
    /// Maximum SCP trials, including rejected trust-region steps.
    pub attempt_limit: u64,
}

/// A joint estimate in the session's stable agent order.
#[derive(Clone, Copy, Debug)]
pub struct Observation<'a> {
    /// States to use for both planning and fallback replay.
    pub states: &'a [State],
    /// Elapsed time since measurement.
    pub age: Duration,
    /// Finite caller-supplied quality from zero to one, higher is better.
    pub quality: f64,
}

/// Exactly one command frame to apply, or no usable command.
#[derive(Clone, Debug, PartialEq)]
pub enum Selection {
    /// First command of a newly replayed plan.
    Fresh(Step),
    /// Next unused command of a previous plan, replayed at this tick.
    Previous(Step),
    /// Zero thrust and angular rates. Only drag slows a moving agent.
    Coast(Step),
    /// No reliable observation or no command passed replay.
    Unavailable,
}

/// Outcome of the planning attempt, independent of fallback availability.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Accepted a complete new plan before the cutoff.
    Accepted,
    /// The remaining allowance fell to the reserve.
    Pressure,
    /// The clock expired or a cooperative time limit stopped the solve.
    Deadline,
    /// The observation was too old.
    Stale,
    /// The quality was invalid or below threshold.
    LowQuality,
    /// The observation, assignment, optimizer or replay failed.
    Rejected(Error),
}

/// Decision and work performed on a single tick.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// The only command eligible for application on this tick.
    pub selection: Selection,
    /// Why the planner returned.
    pub stop: Stop,
    /// Number of SCP trials started, including rejected steps.
    pub attempts: u64,
    /// Accepted SCP updates in the optimizer report, zero if none was returned.
    pub iterations: u64,
}

/// One cooperative, heap-allocating controller per fleet.
#[derive(Debug)]
pub struct Onboard {
    controller: Controller,
    period: Duration,
    policy: Policy,
    pending: std::vec::IntoIter<Step>,
}

impl Onboard {
    /// Use CPU SCP with single shooting and the default convergence tolerances.
    ///
    /// # Errors
    ///
    /// Rejects invalid model or link data, an unrepresentable or zero period,
    /// quality outside `[0, 1]` and a reserve spanning the whole period.
    pub fn new(model: Model, links: Vec<Link>, policy: Policy) -> Result<Self, Error> {
        let controller = Controller::new(model, links)?.with_method(Method::Scp(Device::Cpu));
        let period =
            Duration::try_from_secs_f64(model.dt).map_err(|_| Error::Invalid("tick period"))?;

        if policy.reserve >= period || !(0. ..=1.).contains(&policy.min_quality) {
            return Err(Error::Invalid("tick policy"));
        }

        Ok(Self {
            controller,
            period,
            policy,
            pending: Default::default(),
        })
    }

    /// Discard the queue and optimizer seed after a gap or change in agent order.
    pub fn reset(&mut self) {
        self.controller.reset();
        self.pending = Default::default();
    }

    /// Number of stored commands still eligible for replay.
    #[must_use]
    pub fn remaining(&self) -> usize {
        self.pending.len()
    }

    fn fallback(&mut self, states: &[State], spheres: &[Sphere]) -> Selection {
        if let Some(step) = self.pending.next() {
            if let Ok(next) = self.controller.advance(states, &step.inputs, spheres) {
                return Selection::Previous(Step {
                    inputs: step.inputs,
                    states: next,
                });
            }
            self.reset();
        }

        let inputs = vec![Input::default(); states.len()];

        match self.controller.advance(states, &inputs, spheres) {
            Ok(states) => Selection::Coast(Step { inputs, states }),
            Err(_) => Selection::Unavailable,
        }
    }

    /// Apply the sensor gates, check a fallback, then try a fresh joint plan.
    ///
    /// Pass one forecast role per agent. Call once per applied interval and
    /// [reset](Self::reset) if a command was skipped. Invalid observations
    /// clear all stored commands. A failed solve still consumes the next
    /// checked command. An unsafe queue is discarded in full.
    ///
    /// `remaining` supplies the time left until the caller's deadline. It is
    /// polled on entry, after fallback, before each trial and after the solve.
    /// The earliest deadline wins, including the wall limit of one model
    /// interval. Assignment, QPs and replay can overrun a check. This mode
    /// bounds outer work and rejects late candidates but cannot preempt them.
    pub fn tick(
        &mut self,
        observation: Observation<'_>,
        paths: &[Scenario],
        spheres: &[Sphere],
        mut remaining: impl FnMut() -> Duration,
    ) -> Report {
        let start = Instant::now();
        let mut deadline = self.period;
        let mut left = || {
            deadline = deadline.min(start.elapsed().saturating_add(remaining()));
            deadline.saturating_sub(start.elapsed())
        };
        left();

        let policy = self.policy;
        let states = observation.states;

        let rejected = if observation.age > policy.max_age {
            Some(Stop::Stale)
        } else if !(policy.min_quality..=1.).contains(&observation.quality) {
            Some(Stop::LowQuality)
        } else {
            self.controller
                .validate(states, spheres)
                .err()
                .map(Stop::Rejected)
        };
        if let Some(stop) = rejected {
            self.reset();
            return Report {
                selection: Selection::Unavailable,
                stop,
                attempts: 0,
                iterations: 0,
            };
        }

        // The shifted optimizer seed repeats the final input. Never use it
        // as a substitute for the finite sequence of checked commands.
        let selection = self.fallback(states, spheres);
        let allowance = left();

        if allowance <= policy.reserve {
            self.controller.reset();
            return Report {
                selection,
                stop: if allowance.is_zero() {
                    Stop::Deadline
                } else {
                    Stop::Pressure
                },
                attempts: 0,
                iterations: 0,
            };
        }

        let settings = SqpSettings {
            iteration_limit: policy.attempt_limit,
            time_limit: Some(allowance - policy.reserve),
            ..SqpSettings::default()
        };

        let mut attempts = 0;
        let mut trial_budget = |trial| {
            let allowance = left().saturating_sub(policy.reserve);

            if !allowance.is_zero() {
                attempts = trial;
            }
            allowance
        };

        let budget = Budget {
            trial_budget: Some(&mut trial_budget),
            ..Budget::new(&settings)
        };

        let candidate = self.controller.plan(
            states,
            paths,
            spheres,
            super::Moving::default(),
            Some(states.len()),
            budget,
        );
        let iterations = self.controller.last_report().map_or(0, |r| r.iterations);
        let allowance = left();
        let stop = match candidate {
            Err(Error::Stopped(SqpStatus::TimeLimit) | Error::Assignment(Status::TimeLimit)) => {
                Stop::Deadline
            }
            _ if allowance.is_zero() => Stop::Deadline,
            _ if allowance <= policy.reserve => Stop::Pressure,
            Err(error) => Stop::Rejected(error),
            Ok(plan) => {
                self.pending = plan.steps.into_iter();
                let step = self
                    .pending
                    .next()
                    .expect("a validated horizon is nonempty");
                return Report {
                    selection: Selection::Fresh(step),
                    stop: Stop::Accepted,
                    attempts,
                    iterations,
                };
            }
        };

        self.controller.reset();

        Report {
            selection,
            stop,
            attempts,
            iterations,
        }
    }
}
