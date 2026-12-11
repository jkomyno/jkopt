//! Restarted Halpern PDHG for linear programs.
//!
//! The method is the one implemented by cuPDLPx: PDHG with reflection and
//! Halpern anchoring, restarts driven by the fixed-point error, and a primal
//! weight adapted by a PID controller at each restart. The division of labor
//! is fixed: an [`Engine`] iterates in the working precision, and this module
//! decides when to restart and when to stop from `f64` measurements on the
//! original problem.

mod engine;
mod kkt;
mod scaling;

use core::fmt;
use std::time::{Duration, Instant};

use engine::{CpuEngine, Engine, Movement, ScaledProblem, Steps};
use scaling::Scaling;

use crate::problem::{Bounds, Problem, ProblemError};
use crate::scalar::Precision;

/// Fraction of the inverse spectral norm used as the step size.
const STEP_SAFETY: f64 = 0.998;
/// Restart when the fixed-point error fell to this fraction of its value at the anchor.
const SUFFICIENT_DECAY: f64 = 0.2;
/// Restart at this weaker decay if the error has started to grow again.
const NECESSARY_DECAY: f64 = 0.5;
/// Restart once an epoch is this fraction of all iterations so far.
const ARTIFICIAL_RESTART: f64 = 0.36;
const PID_PROPORTIONAL: f64 = 0.99;
const PID_INTEGRAL: f64 = 0.01;
const PID_SMOOTHING: f64 = 0.3;

/// How a solve is run.
///
/// # Examples
///
/// ```
/// use jkopt::{Precision, Settings};
///
/// let settings = Settings {
///     precision: Precision::F32,
///     tolerance: 1e-5,
///     ..Settings::default()
/// };
/// assert_eq!(settings.check_every, 64);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    /// Precision of the iteration. Residuals are always measured in `f64`.
    pub precision: Precision,
    /// Relative tolerance on the primal residual, dual residual and
    /// objective gap. Defaults to `1e-4`.
    pub tolerance: f64,
    /// Stop after this many iterations. Defaults to no limit.
    pub iteration_limit: u64,
    /// Stop after this much wall-clock time. Defaults to no limit.
    pub time_limit: Option<Duration>,
    /// Iterations between convergence checks. Smaller values react faster
    /// and cost more; each check is about as expensive as two iterations.
    pub check_every: u32,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            precision: Precision::default(),
            tolerance: 1e-4,
            iteration_limit: u64::MAX,
            time_limit: None,
            check_every: 64,
        }
    }
}

/// A setting whose value the solver cannot run with.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SettingsError {
    /// Name of the offending [`Settings`] field.
    pub setting: &'static str,
}

impl fmt::Display for SettingsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "setting `{}` must be positive", self.setting)
    }
}

impl std::error::Error for SettingsError {}

/// Why a solve stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Status {
    /// Every residual is within the tolerance.
    Optimal,
    /// The iteration limit was reached first.
    IterationLimit,
    /// The time limit was reached first.
    TimeLimit,
    /// The iteration produced a non-finite value. The solver state was reset.
    NumericalError,
}

/// Relative optimality measures, computed in `f64` on the original problem.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residuals {
    /// Constraint and bound violation, relative to `1 + ‖bounds‖`.
    pub primal: f64,
    /// Dual infeasibility, relative to `1 + ‖c‖`.
    pub dual: f64,
    /// Gap between primal and dual objective, relative to
    /// `1 + |primal| + |dual|`.
    pub gap: f64,
}

/// The outcome of a solve.
///
/// The point is returned whatever the [`Status`], with the residuals it
/// actually achieves, so a caller on a time budget can decide for itself.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// Why the solve stopped.
    pub status: Status,
    /// Primal values, one per variable.
    pub x: Vec<f64>,
    /// Row multipliers. Reduced costs are `c − Aᵀy`: for a minimization
    /// problem a positive multiplier marks a row at its lower bound.
    pub y: Vec<f64>,
    /// Objective value at `x`.
    pub objective: f64,
    /// The bound on the optimal objective certified by `y`.
    pub dual_objective: f64,
    /// How close the point is to optimal.
    pub residuals: Residuals,
    /// Iterations spent in this solve.
    pub iterations: u64,
    /// Restarts performed in this solve.
    pub restarts: u32,
    /// Wall-clock time of this solve.
    pub solve_time: Duration,
}

/// The primal weight `ω` and the PID state that adapts it across restarts.
#[derive(Debug, Clone, Copy)]
struct PrimalWeight {
    value: f64,
    integral: f64,
}

impl PrimalWeight {
    const INITIAL: Self = Self {
        value: 1.0,
        integral: 0.0,
    };

    /// Moves the weight toward balancing primal and dual progress, given how
    /// far each side travelled during the epoch that just ended.
    fn update(&mut self, primal_drift: f64, dual_drift: f64) {
        let in_range = |d: f64| d > 1e-16 && d < 1e12;
        if !in_range(primal_drift) || !in_range(dual_drift) {
            *self = Self::INITIAL;
            return;
        }
        let error = dual_drift.ln() - primal_drift.ln() - self.value.ln();
        self.integral = PID_SMOOTHING * self.integral + error;
        self.value *= (PID_PROPORTIONAL * error + PID_INTEGRAL * self.integral).exp();
    }
}

/// A warm-startable solver session for one linear program.
///
/// Building the session does the one-off work: scaling the problem,
/// estimating the step size, and loading the engine. Each [`solve`](Self::solve)
/// continues from where the previous one stopped, so a sequence of related
/// problems, such as the steps of a receding-horizon controller or the nodes
/// of a branch-and-bound tree, is expressed by updating the data between
/// solves.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
///
/// // minimize -x0 - 2 x1  subject to  x0 + x1 <= 4,  0 <= x <= 3
/// let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)])?;
/// let problem = Problem::minimize(
///     vec![-1.0, -2.0],
///     a,
///     Bounds::at_most(vec![4.0])?,
///     Bounds::new(vec![0.0, 0.0], vec![3.0, 3.0])?,
/// )?;
/// let mut solver = Solver::new(&problem, Settings::default())?;
/// let solution = solver.solve();
/// assert_eq!(solution.status, Status::Optimal);
/// assert!((solution.objective + 7.0).abs() < 1e-2);
///
/// // Tighten the row and solve again from the previous point.
/// solver.set_row_bounds(Bounds::at_most(vec![3.5])?)?;
/// let next = solver.solve();
/// assert!((next.objective + 6.5).abs() < 1e-2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Solver {
    problem: Problem,
    settings: Settings,
    scaling: Scaling,
    engine: Box<dyn Engine>,
    /// The step size `η`; the primal and dual steps are `η/ω` and `ηω`.
    step: f64,
    weight: PrimalWeight,
}

impl fmt::Debug for Solver {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Solver")
            .field("settings", &self.settings)
            .field("num_vars", &self.problem.num_vars())
            .field("num_rows", &self.problem.num_rows())
            .finish_non_exhaustive()
    }
}

impl Solver {
    /// Prepares a session for `problem`, starting from the origin.
    ///
    /// # Errors
    ///
    /// Returns a [`SettingsError`] when `tolerance` is not a positive number
    /// or `check_every` is zero.
    pub fn new(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        // The negated comparison also rejects NaN.
        let positive = settings.tolerance > 0.0;
        if !positive {
            return Err(SettingsError {
                setting: "tolerance",
            });
        }
        if settings.check_every == 0 {
            return Err(SettingsError {
                setting: "check_every",
            });
        }
        let sign = problem.sense().sign();
        let (scaling, matrix) = Scaling::new(
            problem.constraints(),
            problem.row_bounds(),
            problem.objective(),
        );
        let norm = scaling::max_singular_value(&matrix);
        let step = if norm > 0.0 { STEP_SAFETY / norm } else { 1.0 };
        let (row_lower, row_upper) = scaling.row_bounds(problem.row_bounds());
        let (var_lower, var_upper) = scaling.var_bounds(problem.var_bounds());
        let scaled = ScaledProblem {
            matrix,
            objective: scaling.objective(problem.objective().iter().map(|c| sign * c)),
            row_lower,
            row_upper,
            var_lower,
            var_upper,
        };
        let engine: Box<dyn Engine> = match settings.precision {
            Precision::F32 => Box::new(CpuEngine::<f32>::new(&scaled)),
            Precision::F64 => Box::new(CpuEngine::<f64>::new(&scaled)),
        };
        Ok(Self {
            problem: problem.clone(),
            settings,
            scaling,
            engine,
            step,
            weight: PrimalWeight::INITIAL,
        })
    }

    /// The problem as currently held by the session.
    #[must_use]
    pub fn problem(&self) -> &Problem {
        &self.problem
    }

    /// Replaces the objective coefficients; the next solve starts from the
    /// current point.
    ///
    /// # Errors
    ///
    /// Fails as [`Problem::set_objective`] does, leaving the session unchanged.
    pub fn set_objective(&mut self, objective: Vec<f64>) -> Result<(), ProblemError> {
        self.problem.set_objective(objective)?;
        let sign = self.problem.sense().sign();
        let scaled = self
            .scaling
            .objective(self.problem.objective().iter().map(|c| sign * c));
        self.engine.set_objective(&scaled);
        Ok(())
    }

    /// Replaces the bounds on `A x`; the next solve starts from the current
    /// point.
    ///
    /// # Errors
    ///
    /// Fails as [`Problem::set_row_bounds`] does, leaving the session unchanged.
    pub fn set_row_bounds(&mut self, rows: Bounds) -> Result<(), ProblemError> {
        self.problem.set_row_bounds(rows)?;
        let (lower, upper) = self.scaling.row_bounds(self.problem.row_bounds());
        self.engine.set_row_bounds(&lower, &upper);
        Ok(())
    }

    /// Replaces the bounds on `x`; the next solve starts from the current
    /// point.
    ///
    /// # Errors
    ///
    /// Fails as [`Problem::set_var_bounds`] does, leaving the session unchanged.
    pub fn set_var_bounds(&mut self, vars: Bounds) -> Result<(), ProblemError> {
        self.problem.set_var_bounds(vars)?;
        let (lower, upper) = self.scaling.var_bounds(self.problem.var_bounds());
        self.engine.set_var_bounds(&lower, &upper);
        Ok(())
    }

    /// Starts the next solve from `x` and `y`, given in the units and sign
    /// conventions of [`Solution`].
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `x` does not have one
    /// entry per variable or `y` one entry per row.
    pub fn warm_start(&mut self, x: &[f64], y: &[f64]) -> Result<(), ProblemError> {
        let mismatch = |what, expected, found| ProblemError::DimensionMismatch {
            what,
            expected,
            found,
        };
        if x.len() != self.problem.num_vars() {
            return Err(mismatch("primal start", self.problem.num_vars(), x.len()));
        }
        if y.len() != self.problem.num_rows() {
            return Err(mismatch("dual start", self.problem.num_rows(), y.len()));
        }
        let sign = self.problem.sense().sign();
        let mut x = x.to_vec();
        let mut y: Vec<f64> = y.iter().map(|y| sign * y).collect();
        self.scaling.to_scaled(&mut x, &mut y);
        self.engine.set_iterate(&x, &y);
        Ok(())
    }

    /// Iterates until the point is optimal to the tolerance or a limit is hit.
    ///
    /// The session keeps the returned point and the adapted primal weight, so
    /// calling `solve` again resumes, and calling it after a data update warm
    /// starts.
    pub fn solve(&mut self) -> Solution {
        let start = Instant::now();
        let sign = self.problem.sense().sign();
        let mut x = vec![0.0; self.problem.num_vars()];
        let mut y = vec![0.0; self.problem.num_rows()];
        let mut iterations = 0_u64;
        let mut restarts = 0_u32;
        let mut epoch_iterations = 0_u64;
        // Fixed-point error at the anchor and at the previous check;
        // `None` until the first step of an epoch has measured it.
        let mut anchor_error: Option<(f64, f64)> = None;

        let (status, kkt) = loop {
            let batch = match anchor_error {
                None => 1,
                Some(_) => u64::from(self.settings.check_every),
            }
            .min(self.settings.iteration_limit - iterations)
            .max(1);
            let steps = Steps {
                primal: self.step / self.weight.value,
                dual: self.step * self.weight.value,
            };
            #[allow(clippy::cast_possible_truncation)]
            let movement = self.engine.advance(steps, batch as u32);
            iterations += batch;
            epoch_iterations += batch;
            let error = self.fixed_point_error(movement);

            self.engine.read_candidate(&mut x, &mut y);
            self.scaling.to_original(&mut x, &mut y);
            let kkt = kkt::evaluate(&self.problem, &x, &y);
            if !error.is_finite() || !kkt.worst().is_finite() {
                break (Status::NumericalError, kkt);
            }
            if kkt.worst() <= self.settings.tolerance {
                break (Status::Optimal, kkt);
            }
            if iterations >= self.settings.iteration_limit {
                break (Status::IterationLimit, kkt);
            }
            if self
                .settings
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit)
            {
                break (Status::TimeLimit, kkt);
            }

            let Some((at_anchor, previous)) = anchor_error else {
                anchor_error = Some((error, error));
                continue;
            };
            #[allow(clippy::cast_precision_loss)]
            let restart = restarts == 0
                || error <= SUFFICIENT_DECAY * at_anchor
                || (error <= NECESSARY_DECAY * at_anchor && error > previous)
                || epoch_iterations as f64 >= ARTIFICIAL_RESTART * iterations as f64;
            if restart {
                let drift = self.engine.restart();
                self.weight.update(drift.primal, drift.dual);
                restarts += 1;
                epoch_iterations = 0;
                anchor_error = None;
            } else {
                anchor_error = Some((at_anchor, error));
            }
        };

        if status == Status::NumericalError {
            self.engine
                .set_iterate(&vec![0.0; x.len()], &vec![0.0; y.len()]);
            self.weight = PrimalWeight::INITIAL;
        } else {
            // Continue the next solve from the point being returned.
            self.engine.restart();
        }
        for multiplier in &mut y {
            *multiplier *= sign;
        }
        Solution {
            status,
            x,
            y,
            objective: sign * kkt.primal_objective,
            dual_objective: sign * kkt.dual_objective,
            residuals: Residuals {
                primal: kkt.primal,
                dual: kkt.dual,
                gap: kkt.gap,
            },
            iterations,
            restarts,
            solve_time: start.elapsed(),
        }
    }

    /// The norm of `T(z) − z` in the metric of the PDHG operator, scaled by `η`.
    fn fixed_point_error(&self, movement: Movement) -> f64 {
        let weight = self.weight.value;
        (weight * movement.primal_sq + movement.dual_sq / weight + 2.0 * self.step * movement.cross)
            .max(0.0)
            .sqrt()
    }
}
