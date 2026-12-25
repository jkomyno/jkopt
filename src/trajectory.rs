//! Discrete trajectory optimization for a joint state and simultaneous controls.
//!
//! The driver differentiates the rollout, stage and terminal terms, and optional
//! continuity equations. Use one joint state to couple agents in any callback.
//!
//! ```
//! use jkopt::{Bounds, SqpSettings, SqpStatus};
//! use jkopt::trajectory::{Dual, Method, Model, Shooting, Terms, Trajectory};
//!
//! struct Integrator;
//! impl Model for Integrator {
//!     fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
//!         next[0] = x[0] + u[0];
//!     }
//!     fn terminal(&self, x: &[Dual], terms: &mut Terms) {
//!         terms.cost((x[0] - 1.).square());
//!     }
//! }
//! let bounds = Bounds::new(vec![-0.75], vec![0.75])?;
//! let problem = Trajectory { model: &Integrator, initial: &[0.], controls: &bounds,
//!     scenarios: 0, shooting: Shooting::Single };
//! let plan = problem.solve(&[0.], Method::Sqp, SqpSettings::default())?;
//! assert_eq!(plan.report.status, SqpStatus::Converged);
//! assert!((plan.controls[0] - 0.75).abs() < 1e-6);
//! let stop = problem.solve_bounded_scp(&[0.], jkopt::Device::Cpu,
//!     SqpSettings::default(), |_| std::time::Duration::ZERO)?;
//! assert_eq!(stop.report.status, SqpStatus::TimeLimit);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod adjoint;
mod dual;
#[cfg(feature = "trajectory-check")]
#[doc(hidden)]
pub mod profile;

use std::borrow::Cow;
use std::num::NonZeroUsize;
use std::time::Duration;
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;
#[cfg(target_family = "wasm")]
use web_time::Instant;

use crate::{Bounds, Device, Nlp, SqpError, SqpSettings, SqpStatus};
pub use dual::Dual;

/// Local optimization algorithm.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Method {
    /// Quasi-Newton SQP with line search.
    #[default]
    Sqp,
    /// Sequential convex programming with a trust region and convex QP steps.
    /// The selected backend must support double-precision QPs. WebAssembly
    /// supports only the CPU in this synchronous interface.
    Scp(Device),
}

/// How the state at a stage is obtained.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Shooting {
    /// Propagate from the initial state for the whole horizon.
    #[default]
    Single,
    /// Start a new segment every given number of steps. Equality rows
    /// match the state at the end of one segment to the start of the next.
    Multiple(NonZeroUsize),
}

/// Discrete model of all agents. Callbacks must be deterministic and emit the
/// same rows, in the same order, with constant bounds on every evaluation.
pub trait Model {
    /// Fill the entire next state for zero-based interval `k`.
    fn dynamics(&self, k: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]);

    /// Add running costs and constraints on the start, command and end of an interval.
    fn stage(&self, _k: usize, _x: &[Dual], _u: &[Dual], _next: &[Dual], _terms: &mut Terms) {}

    /// Add costs and constraints on the final state.
    fn terminal(&self, _x: &[Dual], _terms: &mut Terms) {}
}

#[derive(Clone, Debug, PartialEq)]
struct Row {
    name: Cow<'static, str>,
    stage: usize,
    lower: f64,
    upper: f64,
    margin: [f64; 2],
}

/// Accumulator passed to the stage and terminal callbacks.
#[derive(Debug, Default)]
pub struct Terms {
    stage: usize,
    objective: Dual,
    losses: Vec<Dual>,
    rows: Vec<(Row, Dual)>,
}

fn product(a: &[Dual], b: &[Dual]) -> Dual {
    if a.is_empty() || a.len() != b.len() {
        return f64::NAN.into();
    }

    a.iter()
        .zip(b)
        .fold(Dual::default(), |sum, (&x, &y)| sum + x * y)
}

impl Terms {
    /// Add a scalar to the objective, outside the maximum over scenarios.
    pub fn cost(&mut self, value: Dual) {
        self.objective = self.objective + value;
    }

    /// Add to a zero-based scenario's cumulative loss. An invalid index
    /// produces a nonfinite model evaluation.
    pub fn loss(&mut self, scenario: usize, value: Dual) {
        if let Some(total) = self.losses.get_mut(scenario) {
            *total = *total + value;
        } else {
            self.objective = f64::NAN.into();
        }
    }

    /// Require `lower <= value <= upper`. Equal endpoints specify equality.
    /// Use an infinite endpoint to omit that side.
    pub fn bound(
        &mut self,
        name: impl Into<Cow<'static, str>>,
        value: Dual,
        lower: f64,
        upper: f64,
    ) {
        self.guarded(name, value, lower, upper, [0.; 2]);
    }

    /// Require the norm of `offset` (position minus target) to be at most
    /// `radius` at this sample. Call from the selected stage or from `terminal`.
    /// The upper bound on squared distance reserves up to `margin` of slack.
    ///
    /// ```
    /// use jkopt::trajectory::{Dual, Terms};
    /// let mut terms = Terms::default();
    /// let x = Dual::from(2.);
    /// terms.capture("arrival", &[x - 2.1], 0.25, 1e-6);
    /// ```
    ///
    /// Empty offsets, invalid radii or invalid margins fail the model evaluation.
    pub fn capture(
        &mut self,
        name: impl Into<Cow<'static, str>>,
        offset: &[Dual],
        radius: f64,
        margin: f64,
    ) {
        if let Some(limit) = self.distance_limit(radius, margin) {
            self.guarded(
                name,
                product(offset, offset),
                f64::NEG_INFINITY,
                limit,
                [0., margin.min(limit)],
            );
        }
    }

    /// Keep a relative displacement outside a radius at one sample.
    /// The nonnegative margin is in squared distance units. Use
    /// [`Self::miss_distance_chord`] to cover the interval between samples.
    /// Invalid data fails the evaluation as in [`Self::capture`].
    pub fn miss_distance(
        &mut self,
        name: impl Into<Cow<'static, str>>,
        offset: &[Dual],
        radius: f64,
        margin: f64,
    ) {
        if let Some(limit) = self.distance_limit(radius, margin) {
            self.guarded(
                name,
                product(offset, offset),
                limit,
                f64::INFINITY,
                [margin, 0.],
            );
        }
    }

    /// Keep a relative chord outside a radius over the entire interval.
    /// Pass agent minus pursuer at the start and end of the interval. Require
    /// all three Bernstein coefficients of squared distance to clear the
    /// squared radius. This sufficient condition can exclude safe chords.
    ///
    /// ```
    /// use jkopt::trajectory::{Dual, Terms};
    /// let mut terms = Terms::default();
    /// let a = [Dual::from(1.), Dual::from(-1.)];
    /// let b = [Dual::from(2.), Dual::from(1.)];
    /// terms.miss_distance_chord("clearance", &a, &b, 0.5, 1e-6);
    /// ```
    ///
    /// Mismatched dimensions or invalid data as in [`Self::capture`] fail
    /// the evaluation. The margin is in squared distance units.
    pub fn miss_distance_chord(
        &mut self,
        name: impl Into<Cow<'static, str>>,
        start: &[Dual],
        end: &[Dual],
        radius: f64,
        margin: f64,
    ) {
        if let Some(limit) = self.distance_limit(radius, margin) {
            let name = name.into();

            for (a, b) in [(start, start), (start, end), (end, end)] {
                self.guarded(
                    name.clone(),
                    product(a, b),
                    limit,
                    f64::INFINITY,
                    [margin, 0.],
                );
            }
        }
    }

    fn distance_limit(&mut self, radius: f64, margin: f64) -> Option<f64> {
        let limit = radius * radius;

        if radius < 0.
            || margin < 0.
            || !(limit + margin).is_finite()
            || (radius > 0. && limit == 0.)
        {
            self.cost(f64::NAN.into());
            return None;
        }
        Some(limit)
    }

    pub(crate) fn guarded(
        &mut self,
        name: impl Into<Cow<'static, str>>,
        value: Dual,
        lower: f64,
        upper: f64,
        margin: [f64; 2],
    ) {
        self.rows.push((
            Row {
                name: name.into(),
                stage: self.stage,
                lower,
                upper,
                margin,
            },
            value,
        ));
    }
}

/// A shooting problem. Control bounds describe one interval and repeat at every step.
pub struct Trajectory<'a> {
    /// Dynamics, costs and constraint callbacks.
    pub model: &'a dyn Model,
    /// Joint state at observation time.
    pub initial: &'a [f64],
    /// Bounds for one complete joint control.
    pub controls: &'a Bounds,
    /// Number of scenario totals. Zero disables losses. Two or more use an epigraph.
    pub scenarios: usize,
    /// State propagation and continuity policy.
    pub shooting: Shooting,
}

/// Location of a violated row.
#[derive(Clone, Debug, PartialEq)]
pub struct Violation {
    /// Stage index. Terminal terms and scenario totals use the horizon length.
    pub stage: usize,
    /// Zero-based row index in the full transcription.
    pub row: usize,
    /// Constraint label supplied by the model or the transcription.
    pub name: Cow<'static, str>,
    /// Absolute distance from the allowed interval.
    pub amount: f64,
}

/// Diagnostics for the final iterate, including stopped solves.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// Local solver termination reason.
    pub status: SqpStatus,
    /// Number of accepted updates.
    pub iterations: u64,
    /// KKT residual on the transcription, including any continuity rows.
    pub kkt_residual: f64,
    /// Largest violation across the transcription and the rollout from the observation.
    pub violation: f64,
    /// Location of that violation, if any.
    pub worst_row: Option<Violation>,
    /// Indices within the requested absolute tolerance of the largest replayed scenario loss.
    pub active_scenarios: Vec<usize>,
    /// Objective recomputed from replayed states, including the worst loss.
    pub objective: f64,
}

/// Last iterate. Check both solver convergence and replay feasibility
/// (`report.violation <= settings.tolerance`) before accepting a plan.
#[derive(Clone, Debug, PartialEq)]
pub struct Solution {
    /// Flat time-major controls. No auxiliary variables are included.
    pub controls: Vec<f64>,
    /// Replayed joint states after each interval, excluding the initial observation.
    pub states: Vec<Vec<f64>>,
    /// First-order and feasibility diagnostics.
    pub report: Report,
}

impl Solution {
    /// Shift by one interval and hold the final command for one more step.
    /// Use only after accepting the plan and applying its first command.
    #[must_use]
    pub fn shifted_controls(&self) -> Vec<f64> {
        let mut next = self.controls.clone();
        let stride = next.len() / self.states.len().max(1);
        next.copy_within(stride.., 0);
        next
    }
}

struct Transcription<'a> {
    problem: &'a Trajectory<'a>,
    count: usize,
    rows: Vec<Row>,
}

impl Trajectory<'_> {
    fn boundary(&self, k: usize, horizon: usize) -> bool {
        k < horizon && matches!(self.shooting, Shooting::Multiple(n) if k.is_multiple_of(n.get()))
    }

    fn evaluate(
        &self,
        controls: &[Dual],
        nodes: Option<&[Dual]>,
        mut record: impl FnMut(&[Dual]),
    ) -> Terms {
        let mut x: Vec<Dual> = self.initial.iter().copied().map(Dual::from).collect();
        let mut next = x.clone();
        let horizon = controls.len() / self.controls.len();
        let mut boundaries = nodes.map(|v| v.chunks_exact(x.len()));
        let mut terms = Terms {
            stage: 0,
            objective: Dual::default(),
            losses: vec![Dual::default(); self.scenarios],
            rows: Vec::new(),
        };

        for (k, u) in controls.chunks_exact(self.controls.len()).enumerate() {
            terms.stage = k;
            next.fill(f64::NAN.into());
            self.model.dynamics(k, &x, u, &mut next);

            if next
                .iter()
                .any(|d| !d.value.is_finite() || !d.tangent.is_finite())
            {
                terms.objective = f64::NAN.into();
            }
            self.model.stage(k, &x, u, &next, &mut terms);
            record(&next);

            if self.boundary(k + 1, horizon) {
                let node = boundaries.as_mut().and_then(Iterator::next);

                for (j, v) in next.iter_mut().enumerate() {
                    let start = node.map_or(*v, |values| values[j]);
                    terms.bound("continuity", *v - start, 0., 0.);
                    *v = start;
                }
            }

            std::mem::swap(&mut x, &mut next);
        }

        terms.stage = horizon;
        self.model.terminal(&x, &mut terms);

        // A single loss belongs directly in the objective. Introducing
        // an auxiliary variable here creates a needless curved constraint.
        if self.scenarios == 1 {
            terms.cost(terms.losses[0]);
        }
        terms
    }

    /// Optimize an integral number of control frames. Seeds are projected into
    /// their boxes. Multiple shooting nodes and the epigraph are regenerated
    /// from this rollout. The timer includes transcription and replay.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid dimensions, inconsistent rows, nonfinite
    /// model data or solver setup failures. A stopped solve returns its report.
    pub fn solve(
        &self,
        seed: &[f64],
        method: Method,
        settings: SqpSettings,
    ) -> Result<Solution, SqpError> {
        self.optimize(seed, method, settings, None)
    }

    /// Run SCP with a limit on attempted trust-region steps, including retries.
    ///
    /// `settings.iteration_limit` caps attempts. Before each one, `trial_budget` receives
    /// its one-based index and returns the total time remaining for the solve.
    /// Each reading can shorten the deadline, including for the next QP.
    /// Returning zero stops with [`SqpStatus::TimeLimit`].
    /// An already converged seed needs no attempts. The report still counts
    /// accepted updates. Inner QPs, setup and replay use cooperative time checks
    /// and allocate on the heap. This provides no hard wall-clock guarantee.
    ///
    /// # Errors
    ///
    /// As for [`Self::solve`]. The device must support SCP.
    pub fn solve_bounded_scp(
        &self,
        seed: &[f64],
        device: Device,
        settings: SqpSettings,
        mut trial_budget: impl FnMut(u64) -> Duration,
    ) -> Result<Solution, SqpError> {
        let start = Instant::now();
        let mut limit = Duration::MAX;
        let mut remaining = |i| {
            limit = limit.min(start.elapsed().saturating_add(trial_budget(i)));
            limit.saturating_sub(start.elapsed())
        };
        let mut solution =
            self.optimize(seed, Method::Scp(device), settings, Some(&mut remaining))?;

        if start.elapsed() >= limit && solution.report.status != SqpStatus::Interrupted {
            solution.report.status = SqpStatus::TimeLimit;
        }

        Ok(solution)
    }

    fn optimize(
        &self,
        seed: &[f64],
        method: Method,
        mut settings: SqpSettings,
        trial_budget: Option<&mut dyn FnMut(u64) -> Duration>,
    ) -> Result<Solution, SqpError> {
        let start = Instant::now();
        let width = self.controls.len();

        if self.initial.is_empty()
            || width == 0
            || seed.is_empty()
            || !seed.len().is_multiple_of(width)
            || !self.initial.iter().chain(seed).all(|v| v.is_finite())
            || self.scenarios > u32::MAX as usize
        {
            return Err(SqpError::InvalidStart);
        }

        if let Method::Scp(device) = method
            && (matches!(device, Device::CpuGrid { .. } | Device::CudaGrid { .. })
                || (cfg!(target_family = "wasm") && device != Device::Cpu))
        {
            return Err(SqpError::InvalidSubproblem);
        }

        let horizon = seed.len() / width;
        let mut lower = self.controls.lower().repeat(horizon);
        let mut upper = self.controls.upper().repeat(horizon);
        let inputs = seed
            .iter()
            .enumerate()
            .map(|(i, &v)| Dual::from(v.clamp(lower[i], upper[i])))
            .collect::<Vec<_>>();
        let mut initial = inputs.iter().map(|x| x.value).collect::<Vec<_>>();
        let mut k = 0;
        let mut terms = self.evaluate(&inputs, None, |next| {
            k += 1;

            if self.boundary(k, horizon) {
                initial.extend(next.iter().map(|v| v.value));
            }
        });
        lower.resize(initial.len(), f64::NEG_INFINITY);
        upper.resize(initial.len(), f64::INFINITY);

        if self.scenarios > 1 {
            let z = terms.worst();
            initial.push(z);
            lower.push(f64::NEG_INFINITY);
            upper.push(f64::INFINITY);
            terms.epigraph(z.into());
        }

        let vars = Bounds::new(lower, upper).map_err(|_| SqpError::InvalidStart)?;
        let mut definitions = Vec::new();
        let mut lower = Vec::new();
        let mut upper = Vec::new();

        for (r, v) in terms.rows {
            // Optional per-side safety margins cannot displace a feasible seed.
            let room = |slack: f64, margin: f64| {
                if slack >= 0. {
                    margin.min(slack)
                } else {
                    margin
                }
            };
            lower.push(r.lower + room(v.value - r.lower, r.margin[0]));
            upper.push(r.upper - room(r.upper - v.value, r.margin[1]));
            definitions.push(r);
        }

        let rows = Bounds::new(lower, upper).map_err(|_| SqpError::InvalidSubproblem)?;
        let transcription = Transcription {
            problem: self,
            count: seed.len(),
            rows: definitions,
        };

        let limit = settings.time_limit;
        let tolerance = settings.tolerance;
        let control = settings.control.clone();
        settings.time_limit = limit.map(|t| t.saturating_sub(start.elapsed()));
        let device = match method {
            Method::Sqp => None,
            Method::Scp(device) => Some(device),
        };

        let solved = crate::nlp::solve_local(
            &transcription,
            &initial,
            &rows,
            &vars,
            settings,
            device,
            trial_budget,
        )?;

        let mut controls = solved.x;
        let z = controls.last().copied().unwrap_or_default();
        let evaluated = if matches!(self.shooting, Shooting::Multiple(_)) {
            Some(transcription.at(&controls, None)?)
        } else {
            None
        };
        controls.truncate(seed.len());

        let mut states = Vec::with_capacity(horizon);
        let inputs: Vec<_> = controls.iter().copied().map(Dual::from).collect();
        let mut replay = self.evaluate(&inputs, None, |s| {
            states.push(s.iter().map(|v| v.value).collect())
        });
        let worst = replay.worst();
        let active_scenarios = replay
            .losses
            .iter()
            .enumerate()
            .filter_map(|(i, l)| (worst - l.value <= tolerance).then_some(i))
            .collect();

        let objective = replay.objective.value + if self.scenarios > 1 { worst } else { 0. };

        if self.scenarios > 1 {
            replay.epigraph(z.into());
        }
        if !objective.is_finite() || !transcription.valid(&replay) {
            return Err(SqpError::NonFiniteEvaluation);
        }

        let mut worst_row: Option<Violation> = None;

        for terms in evaluated.iter().chain([&replay]) {
            for (i, (r, v)) in terms.rows.iter().enumerate() {
                let amount = (rows.lower()[i] - v.value).max(v.value - rows.upper()[i]);

                if amount > worst_row.as_ref().map_or(0., |w| w.amount) {
                    worst_row = Some(Violation {
                        stage: r.stage,
                        row: i,
                        name: r.name.clone(),
                        amount,
                    });
                }
            }
        }

        let violation = worst_row.as_ref().map_or(0., |r| r.amount);
        let status = if control.is_some_and(|c| c.is_cancelled()) {
            SqpStatus::Interrupted
        } else if limit.is_some_and(|t| start.elapsed() >= t) {
            SqpStatus::TimeLimit
        } else {
            solved.status
        };

        let report = Report {
            status,
            iterations: solved.iterations,
            kkt_residual: solved.kkt_residual,
            violation,
            worst_row,
            active_scenarios,
            objective,
        };
        Ok(Solution {
            controls,
            states,
            report,
        })
    }
}

impl Terms {
    fn worst(&self) -> f64 {
        self.losses
            .iter()
            .map(|v| v.value)
            .reduce(f64::max)
            .unwrap_or_default()
    }

    fn epigraph(&mut self, z: Dual) {
        self.cost(z);

        for i in 0..self.losses.len() {
            self.bound("scenario", self.losses[i] - z, f64::NEG_INFINITY, 0.);
        }
    }
}

impl Transcription<'_> {
    fn valid(&self, terms: &Terms) -> bool {
        let finite = |x: Dual| x.value.is_finite() && x.tangent.is_finite();
        finite(terms.objective)
            && terms.rows.len() == self.rows.len()
            && terms
                .rows
                .iter()
                .zip(&self.rows)
                .all(|((r, v), expected)| r == expected && finite(*v))
    }

    fn at(&self, x: &[f64], column: Option<usize>) -> Result<Terms, SqpError> {
        let args: Vec<_> = x
            .iter()
            .enumerate()
            .map(|(j, &value)| Dual {
                value,
                tangent: f64::from(column == Some(j)),
            })
            .collect();
        let (controls, tail) = args.split_at(self.count);
        let (nodes, z) = tail.split_at(tail.len() - usize::from(self.problem.scenarios > 1));
        let mut terms = self.problem.evaluate(controls, Some(nodes), |_| {});

        if let Some(&v) = z.first() {
            terms.epigraph(v);
        }
        if !self.valid(&terms) {
            return Err(SqpError::NonFiniteEvaluation);
        }

        Ok(terms)
    }
}

impl Nlp for Transcription<'_> {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let Ok(terms) = self.at(x, None) else {
            return f64::NAN;
        };

        for (out, (_, v)) in rows.iter_mut().zip(terms.rows) {
            *out = v.value;
        }

        terms.objective.value
    }

    fn derivatives(
        &self,
        x: &[f64],
        gradient: &mut [f64],
        jacobian: &mut Vec<(usize, usize, f64)>,
    ) {
        #[cfg(feature = "trajectory-check")]
        let _timer = profile::Phase::Jacobian.start();
        // Below 24 variables the savings did not consistently cover block assembly.
        let structured =
            x.len() >= 24 && x.len() >= self.problem.initial.len() + self.problem.controls.len();

        #[cfg(feature = "trajectory-check")]
        let forced = profile::forced();
        #[cfg(feature = "trajectory-check")]
        let (structured, automatic) = (forced.unwrap_or(structured), forced.is_none());
        #[cfg(not(feature = "trajectory-check"))]
        let automatic = true;

        if structured {
            let start = jacobian.len();

            match self.structured(x, gradient, jacobian) {
                Ok(()) => return,
                Err(adjoint::Failure::Arithmetic) if automatic => {
                    jacobian.truncate(start);
                }
                Err(_) => {
                    gradient[0] = f64::NAN;
                    return;
                }
            }
        }
        self.forward(x, gradient, jacobian);
    }
}

impl Transcription<'_> {
    fn forward(&self, x: &[f64], gradient: &mut [f64], jacobian: &mut Vec<(usize, usize, f64)>) {
        for (j, g) in gradient.iter_mut().enumerate() {
            let Ok(terms) = self.at(x, Some(j)) else {
                *g = f64::NAN;
                return;
            };
            *g = terms.objective.tangent;

            for (i, (_, v)) in terms.rows.into_iter().enumerate() {
                if v.tangent != 0. {
                    jacobian.push((i, j, v.tangent));
                }
            }
        }
    }
}

/// Compare both derivative paths with central differences, including free segment nodes.
#[cfg(any(test, feature = "trajectory-check"))]
#[doc(hidden)]
pub fn check_derivatives(problem: &Trajectory<'_>, x: &[f64]) {
    for shooting in [
        Shooting::Single,
        Shooting::Multiple(NonZeroUsize::MIN),
        Shooting::Multiple(NonZeroUsize::new(2).unwrap()),
    ] {
        let problem = Trajectory {
            shooting,
            ..*problem
        };
        let count = x.len() - usize::from(problem.scenarios > 1);
        let inputs = x[..count]
            .iter()
            .copied()
            .map(Dual::from)
            .collect::<Vec<_>>();

        let mut point = x[..count].to_vec();
        let mut k = 0;
        let mut terms = problem.evaluate(&inputs, None, |state| {
            k += 1;

            if problem.boundary(k, count / problem.controls.len()) {
                point.extend(state.iter().map(|d| d.value));
            }
        });

        if problem.scenarios > 1 {
            point.push(x[count]);
            terms.epigraph(x[count].into());
        }

        let nlp = Transcription {
            problem: &problem,
            count,
            rows: terms.rows.into_iter().map(|(r, _)| r).collect(),
        };
        let m = nlp.rows.len();
        let dense = |structured: bool| {
            let mut rows = vec![vec![0.; point.len()]; m];

            let mut gradient = vec![f64::NAN; point.len()];
            let mut jac = Vec::new();

            if structured {
                nlp.structured(&point, &mut gradient, &mut jac).unwrap();
            } else {
                nlp.forward(&point, &mut gradient, &mut jac);
            }

            for (i, j, v) in jac {
                rows[i][j] += v;
            }
            rows.push(gradient);
            rows
        };
        let reference = dense(false);
        let actual = dense(true);
        let h = 1e-5;

        for j in 0..point.len() {
            let evaluate = |delta: f64| {
                let mut trial = point.clone();
                trial[j] += delta;

                let mut values = vec![0.; m];
                let objective = nlp.values(&trial, &mut values);
                values.push(objective);
                values
            };
            let plus = evaluate(h);
            let minus = evaluate(-h);

            for i in 0..=m {
                let numeric = (plus[i] - minus[i]) / (2. * h);
                let forward = reference[i][j];
                let structured = actual[i][j];
                assert!(
                    (numeric - forward).abs() < 1e-7
                        && (numeric - structured).abs() < 1e-7
                        && (forward - structured).abs() < 1e-7,
                    "{shooting:?}, row {i}, column {j}, numeric {numeric}, forward {forward}, structured {structured}"
                );
            }
        }
    }
}
