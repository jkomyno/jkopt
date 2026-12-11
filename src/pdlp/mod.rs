//! Restarted Halpern PDHG for linear programs.
//!
//! The method is the one implemented by cuPDLPx: PDHG with reflection and
//! Halpern anchoring, restarts driven by the fixed-point error, and a primal
//! weight adapted by a PID controller at each restart. The division of labor
//! is fixed: an [`Engine`] iterates in the working precision, and this module
//! decides when to restart and when to stop from `f64` measurements on the
//! original problem.
//!
//! The solution itself is accumulated here in `f64`. The engine only ever
//! iterates on a correction to the current *center*, and every restart moves
//! the center to the restart point and hands the engine the problem shifted
//! by it. A restart therefore doubles as a step of iterative refinement, at
//! the cost of the two matrix products the convergence check computes anyway.

mod engine;
#[cfg(any(feature = "wgpu", feature = "cuda"))]
mod gpu;
mod kkt;
mod scaling;

use core::fmt;
use core::time::Duration;
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;

use engine::{Centered, CpuEngine, Engine, Movement, Steps, block_on};
use kkt::{Kkt, Products};
use scaling::Scaling;
#[cfg(target_family = "wasm")]
use web_time::Instant;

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
/// Iterations before the first convergence check of an epoch.
const FIRST_CHECK: u64 = 8;
/// Relative residuals at or below this are `f64` rounding, not signal.
const RESIDUAL_NOISE: f64 = 1e-15;
const PID_PROPORTIONAL: f64 = 0.99;
const PID_INTEGRAL: f64 = 0.01;
const PID_SMOOTHING: f64 = 0.3;

/// Where the iteration runs.
///
/// Every variant exists in every build, so a program can offer the choice
/// without conditional compilation. Asking for a device this build or this
/// machine does not have fails in [`Solver::new`].
///
/// # Examples
///
/// ```
/// use jkopt::{Device, Settings};
///
/// assert_eq!(Settings::default().device, Device::Cpu);
/// assert_eq!(Device::Wgpu.to_string(), "wgpu");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Device {
    /// The CPU, on [`Settings::threads`] threads. Always available.
    #[default]
    Cpu,
    /// The default GPU, through Metal, Vulkan, DirectX 12 or WebGPU. Needs
    /// the `wgpu` feature. Most such devices only compute in `f32`.
    Wgpu,
    /// The first NVIDIA GPU, through CUDA. Needs the `cuda` feature.
    Cuda,
}

impl fmt::Display for Device {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Cpu => "cpu",
            Self::Wgpu => "wgpu",
            Self::Cuda => "cuda",
        })
    }
}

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
    /// Device the iteration runs on. Residuals are always measured on the
    /// host.
    pub device: Device,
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
    /// Threads the CPU device iterates on. Defaults to one; more need the
    /// `threads` feature. Other devices ignore it.
    pub threads: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            device: Device::default(),
            precision: Precision::default(),
            tolerance: 1e-4,
            iteration_limit: u64::MAX,
            time_limit: None,
            check_every: 64,
            threads: 1,
        }
    }
}

/// A setting whose value the solver cannot run with.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SettingsError {
    /// A setting that must be positive is zero, negative or NaN.
    NotPositive {
        /// Name of the offending [`Settings`] field.
        setting: &'static str,
    },
    /// The device cannot be used: this build was compiled without its
    /// feature, or the machine has no such device.
    DeviceUnavailable {
        /// The device that was asked for.
        device: Device,
    },
    /// More than one thread was asked for, and this build was compiled
    /// without the `threads` feature or the system could not start them.
    ThreadsUnavailable,
    /// The device exists but cannot compute in the requested precision.
    PrecisionUnsupported {
        /// The device that was asked for.
        device: Device,
        /// The precision it cannot compute in.
        precision: Precision,
    },
}

impl fmt::Display for SettingsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositive { setting } => write!(f, "setting `{setting}` must be positive"),
            Self::DeviceUnavailable { device } => write!(
                f,
                "device `{device}` is not available: it needs the `{device}` feature and a matching device"
            ),
            Self::ThreadsUnavailable => {
                f.write_str("more than one thread needs the `threads` feature")
            }
            Self::PrecisionUnsupported { device, precision } => {
                write!(f, "device `{device}` cannot compute in {precision}")
            }
        }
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
    /// The device stopped answering or rejected a kernel. The solver state
    /// was reset.
    DeviceError,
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
    /// The weight under which primal and dual residuals were most balanced,
    /// with that imbalance; the fallback when an update cannot be trusted.
    best: (f64, f64),
}

impl PrimalWeight {
    const INITIAL: Self = Self {
        value: 1.0,
        integral: 0.0,
        best: (1.0, f64::INFINITY),
    };

    /// Moves the weight toward balancing primal and dual progress, given how
    /// far each side travelled during the epoch that just ended and the
    /// residuals where it ended.
    fn update(&mut self, primal_drift: f64, dual_drift: f64, kkt: &Kkt) {
        let in_range = |d: f64| d > 1e-16 && d < 1e12;
        // A residual at rounding level says nothing about balance: with every
        // variable boxed, for example, the dual residual is always zero.
        let ratio = kkt.dual / kkt.primal;
        let comparable = kkt.dual > RESIDUAL_NOISE && kkt.primal > RESIDUAL_NOISE;
        let balanced = !comparable || (ratio > 1e-8 && ratio < 1e8);
        if in_range(primal_drift) && in_range(dual_drift) && balanced {
            let error = dual_drift.ln() - primal_drift.ln() - self.value.ln();
            self.integral = PID_SMOOTHING * self.integral + error;
            self.value *= (PID_PROPORTIONAL * error + PID_INTEGRAL * self.integral).exp();
        } else {
            self.value = self.best.0;
            self.integral = 0.0;
        }
        let imbalance = ratio.log10().abs();
        if comparable && imbalance < self.best.1 {
            self.best = (self.value, imbalance);
        }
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
    /// The point the engine's corrections are relative to, in original units
    /// and with multipliers in minimization form.
    center_x: Vec<f64>,
    center_y: Vec<f64>,
    /// Whether an earlier solve has already restarted away from its start.
    restarted: bool,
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
    /// Returns a [`SettingsError`] when `tolerance` is not a positive number,
    /// `check_every` or `threads` is zero, the device or the threads are not
    /// available, or the device cannot compute in the requested precision.
    ///
    /// # Panics
    ///
    /// On `wasm32`, when the device is a GPU: bringing one up there cannot
    /// block. Use [`new_async`](Self::new_async).
    pub fn new(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        block_on(Self::new_async(problem, settings))
    }

    /// Prepares a session as [`new`](Self::new) does, without blocking the
    /// thread while a device comes up. This is the constructor for a GPU in
    /// a browser; on other targets it completes without waiting.
    ///
    /// # Errors
    ///
    /// Fails as [`new`](Self::new) does.
    ///
    /// # Examples
    ///
    /// See [`solve_async`](Self::solve_async).
    pub async fn new_async(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        // The negated comparison also rejects NaN.
        let positive = settings.tolerance > 0.0;
        if !positive {
            return Err(SettingsError::NotPositive {
                setting: "tolerance",
            });
        }
        if settings.check_every == 0 {
            return Err(SettingsError::NotPositive {
                setting: "check_every",
            });
        }
        if settings.threads == 0 {
            return Err(SettingsError::NotPositive { setting: "threads" });
        }
        let (scaling, matrix) = Scaling::new(
            problem.constraints(),
            problem.row_bounds(),
            problem.objective(),
        );
        let norm = scaling::max_singular_value(&matrix);
        let step = if norm > 0.0 { STEP_SAFETY / norm } else { 1.0 };
        let engine: Box<dyn Engine> = match (settings.device, settings.precision) {
            (Device::Cpu, Precision::F32) => {
                Box::new(CpuEngine::<f32>::new(&matrix, settings.threads)?)
            }
            (Device::Cpu, Precision::F64) => {
                Box::new(CpuEngine::<f64>::new(&matrix, settings.threads)?)
            }
            #[cfg(any(feature = "wgpu", feature = "cuda"))]
            (device, precision) => gpu::engine(&matrix, device, precision).await?,
            #[cfg(not(any(feature = "wgpu", feature = "cuda")))]
            (device, _) => return Err(SettingsError::DeviceUnavailable { device }),
        };
        Ok(Self {
            center_x: vec![0.0; problem.num_vars()],
            center_y: vec![0.0; problem.num_rows()],
            problem: problem.clone(),
            settings,
            scaling,
            engine,
            step,
            weight: PrimalWeight::INITIAL,
            restarted: false,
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
        self.problem.set_objective(objective)
    }

    /// Replaces the bounds on `A x`; the next solve starts from the current
    /// point.
    ///
    /// # Errors
    ///
    /// Fails as [`Problem::set_row_bounds`] does, leaving the session unchanged.
    pub fn set_row_bounds(&mut self, rows: Bounds) -> Result<(), ProblemError> {
        self.problem.set_row_bounds(rows)
    }

    /// Replaces the bounds on `x`; the next solve starts from the current
    /// point.
    ///
    /// # Errors
    ///
    /// Fails as [`Problem::set_var_bounds`] does, leaving the session unchanged.
    pub fn set_var_bounds(&mut self, vars: Bounds) -> Result<(), ProblemError> {
        self.problem.set_var_bounds(vars)
    }

    /// Starts the next solve from `x` and `y`, given in the units and sign
    /// conventions of [`Solution`].
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `x` does not have one
    /// entry per variable or `y` one entry per row, and
    /// [`ProblemError::NonFiniteStart`] when an entry is NaN or infinite. The
    /// session is unchanged on error.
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
        for (what, values) in [("primal start", x), ("dual start", y)] {
            if let Some(index) = values.iter().position(|value| !value.is_finite()) {
                return Err(ProblemError::NonFiniteStart { what, index });
            }
        }
        let sign = self.problem.sense().sign();
        self.center_x.copy_from_slice(x);
        for (center, y) in self.center_y.iter_mut().zip(y) {
            *center = sign * y;
        }
        Ok(())
    }

    /// Iterates until the point is optimal to the tolerance or a limit is hit.
    ///
    /// The session keeps the returned point and the adapted primal weight, so
    /// calling `solve` again resumes, and calling it after a data update warm
    /// starts. A start that is already optimal returns without iterating.
    ///
    /// # Panics
    ///
    /// On `wasm32`, when the device is a GPU: waiting for one there cannot
    /// block. Use [`solve_async`](Self::solve_async).
    pub fn solve(&mut self) -> Solution {
        block_on(self.solve_async())
    }

    /// Solves as [`solve`](Self::solve) does, yielding to the caller's
    /// executor whenever the device has to be waited for. A CPU solve never
    /// yields.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::future::Future;
    /// use std::pin::pin;
    /// use std::task::{Context, Poll, Waker};
    ///
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    ///
    /// let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)])?;
    /// let problem = Problem::minimize(
    ///     vec![-1.0, -2.0],
    ///     a,
    ///     Bounds::at_most(vec![4.0])?,
    ///     Bounds::new(vec![0.0, 0.0], vec![3.0, 3.0])?,
    /// )?;
    /// let mut solver = Solver::new(&problem, Settings::default())?;
    ///
    /// // In a browser, hand the future to the page's executor instead, for
    /// // example with `wasm_bindgen_futures::spawn_local`. On the CPU it is
    /// // complete on the first poll.
    /// let mut solve = pin!(solver.solve_async());
    /// let mut context = Context::from_waker(Waker::noop());
    /// let Poll::Ready(solution) = solve.as_mut().poll(&mut context) else {
    ///     unreachable!("a CPU solve never waits");
    /// };
    /// assert_eq!(solution.status, Status::Optimal);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub async fn solve_async(&mut self) -> Solution {
        let start = Instant::now();
        let (rows, cols) = (self.problem.num_rows(), self.problem.num_vars());
        // The candidate in original units, the engine's correction, and the
        // products `A x` and `Aᵀ y` at the candidate.
        let (mut x, mut y) = (vec![0.0; cols], vec![0.0; rows]);
        let (mut correction_x, mut correction_y) = (vec![0.0; cols], vec![0.0; rows]);
        let mut products = Products::default();
        let mut iterations = 0_u64;
        let mut restarts = 0_u32;
        let mut epoch_iterations = 0_u64;
        // Fixed-point error at the start of the epoch and at the previous
        // check; `None` until the first step of an epoch has measured it.
        let mut epoch_error: Option<(f64, f64)> = None;

        let mut kkt =
            self.evaluate_candidate(&correction_x, &correction_y, &mut x, &mut y, &mut products);
        let status = loop {
            if !kkt.worst().is_finite() {
                break Status::NumericalError;
            }
            if kkt.worst() <= self.settings.tolerance {
                break Status::Optimal;
            }
            if iterations >= self.settings.iteration_limit {
                break Status::IterationLimit;
            }
            if self
                .settings
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit)
            {
                break Status::TimeLimit;
            }

            if epoch_iterations == 0 {
                // Start an epoch at the candidate just evaluated.
                self.recenter(&x, &y, &products);
                epoch_error = None;
            }
            // Checks are spaced geometrically at the start of an epoch, so a
            // solve that starts close to optimal finds out quickly, and then
            // settle at the configured spacing.
            let batch = match epoch_error {
                None => 1,
                Some(_) => {
                    let spacing = u64::from(self.settings.check_every);
                    epoch_iterations
                        .next_power_of_two()
                        .clamp(FIRST_CHECK.min(spacing), spacing)
                }
            }
            .min(self.settings.iteration_limit - iterations);
            let steps = Steps {
                primal: self.step / self.weight.value,
                dual: self.step * self.weight.value,
            };
            #[allow(clippy::cast_possible_truncation)]
            let Ok(movement) = self.engine.advance(steps, batch as u32).await else {
                break Status::DeviceError;
            };
            iterations += batch;
            epoch_iterations += batch;
            let error = self.fixed_point_error(movement);
            if !error.is_finite() {
                break Status::NumericalError;
            }
            let Some((at_start, previous)) = epoch_error else {
                // The first step only measures the error at the epoch start.
                epoch_error = Some((error, error));
                if iterations >= self.settings.iteration_limit {
                    // The limit ends the solve on this step, so it is the
                    // point to report.
                    self.engine
                        .read_candidate(&mut correction_x, &mut correction_y);
                    kkt = self.evaluate_candidate(
                        &correction_x,
                        &correction_y,
                        &mut x,
                        &mut y,
                        &mut products,
                    );
                }
                continue;
            };

            self.engine
                .read_candidate(&mut correction_x, &mut correction_y);
            kkt = self.evaluate_candidate(
                &correction_x,
                &correction_y,
                &mut x,
                &mut y,
                &mut products,
            );
            #[allow(clippy::cast_precision_loss)]
            let restart = !self.restarted
                || error <= SUFFICIENT_DECAY * at_start
                || (error <= NECESSARY_DECAY * at_start && error > previous)
                || epoch_iterations as f64 >= ARTIFICIAL_RESTART * iterations as f64;
            if restart {
                self.weight.update(
                    scaling::norm(&correction_x),
                    scaling::norm(&correction_y),
                    &kkt,
                );
                self.restarted = true;
                restarts += 1;
                epoch_iterations = 0;
            } else {
                epoch_error = Some((at_start, error));
            }
        };

        if matches!(status, Status::NumericalError | Status::DeviceError) {
            self.center_x.fill(0.0);
            self.center_y.fill(0.0);
            self.weight = PrimalWeight::INITIAL;
            self.restarted = false;
        } else {
            // Continue the next solve from the point being returned.
            self.center_x.copy_from_slice(&x);
            self.center_y.copy_from_slice(&y);
        }
        let sign = self.problem.sense().sign();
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

    /// Forms the candidate `center + correction` in original units in `x` and
    /// `y`, and measures it.
    fn evaluate_candidate(
        &self,
        correction_x: &[f64],
        correction_y: &[f64],
        x: &mut [f64],
        y: &mut [f64],
        products: &mut Products,
    ) -> Kkt {
        x.copy_from_slice(correction_x);
        y.copy_from_slice(correction_y);
        self.scaling.to_original(x, y);
        let vars = self.problem.var_bounds();
        for (((x, center), &lower), &upper) in x
            .iter_mut()
            .zip(&self.center_x)
            .zip(vars.lower())
            .zip(vars.upper())
        {
            *x = (*x + center).clamp(lower, upper);
        }
        for (y, center) in y.iter_mut().zip(&self.center_y) {
            *y += center;
        }
        kkt::evaluate(&self.problem, x, y, products)
    }

    /// Moves the center to `(x, y)`, given in original units with their
    /// products, and hands the engine the problem relative to it.
    fn recenter(&mut self, x: &[f64], y: &[f64], products: &Products) {
        let problem = &self.problem;
        let sign = problem.sense().sign();
        let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
        self.center_x.copy_from_slice(x);
        self.center_y.copy_from_slice(y);
        let reduced_cost = problem
            .objective()
            .iter()
            .zip(&products.aty)
            .map(|(c, aty)| sign * c - aty);
        let shift = |bounds: &[f64], by: &[f64]| -> Vec<f64> {
            bounds
                .iter()
                .zip(by)
                .map(|(bound, by)| bound - by)
                .collect()
        };
        self.engine.recenter(&Centered {
            objective: &self.scaling.objective(reduced_cost),
            row_lower: &self
                .scaling
                .rows(shift(rows.lower(), &products.activity).into_iter()),
            row_upper: &self
                .scaling
                .rows(shift(rows.upper(), &products.activity).into_iter()),
            var_lower: &self.scaling.vars(shift(vars.lower(), x).into_iter()),
            var_upper: &self.scaling.vars(shift(vars.upper(), x).into_iter()),
            dual_center: &self.scaling.duals(y.iter().copied()),
        });
    }

    /// The norm of `T(z) − z` in the metric of the PDHG operator, scaled by `η`.
    fn fixed_point_error(&self, movement: Movement) -> f64 {
        let weight = self.weight.value;
        (weight * movement.primal_sq + movement.dual_sq / weight + 2.0 * self.step * movement.cross)
            .max(0.0)
            .sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::engine::{DeviceFailure, Pending};
    use super::*;
    use crate::sparse::Csr;

    /// A device that answers nothing.
    struct Unplugged;

    impl Engine for Unplugged {
        fn recenter(&mut self, _: &Centered<'_>) {}

        fn advance(&mut self, _: Steps, _: u32) -> Pending<'_, Result<Movement, DeviceFailure>> {
            Box::pin(core::future::ready(Err(DeviceFailure)))
        }

        fn read_candidate(&self, _: &mut [f64], _: &mut [f64]) {}
    }

    /// minimize −x − 2y  subject to  x + y ≤ 4,  x + 3y ≤ 6,  x, y ≥ 0
    fn problem() -> Problem {
        let entries = [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)];
        Problem::minimize(
            vec![-1.0, -2.0],
            Csr::from_triplets(2, 2, entries).expect("a valid matrix"),
            Bounds::new(vec![f64::NEG_INFINITY; 2], vec![4.0, 6.0]).expect("valid bounds"),
            Bounds::new(vec![0.0; 2], vec![f64::INFINITY; 2]).expect("valid bounds"),
        )
        .expect("a valid problem")
    }

    #[test]
    fn a_device_failure_resets_the_session() {
        let limited = Settings {
            iteration_limit: 24,
            ..Settings::default()
        };
        let mut solver = Solver::new(&problem(), limited).expect("valid settings");
        // Move the session away from its start, so a reset is observable.
        assert_eq!(solver.solve().status, Status::IterationLimit);
        assert!(solver.center_x.iter().any(|&x| x != 0.0));

        let working = core::mem::replace(&mut solver.engine, Box::new(Unplugged));
        assert_eq!(solver.solve().status, Status::DeviceError);
        assert!(solver.center_x.iter().all(|&x| x == 0.0));
        assert!(solver.center_y.iter().all(|&y| y == 0.0));

        // With the device back, the session solves as a new one does.
        solver.engine = working;
        solver.settings = Settings::default();
        let resumed = solver.solve();
        let fresh = Solver::new(&problem(), Settings::default())
            .expect("valid settings")
            .solve();
        assert_eq!(resumed.status, Status::Optimal);
        assert_eq!(resumed.iterations, fresh.iterations);
        assert_eq!(resumed.objective.to_bits(), fresh.objective.to_bits());
    }
}
