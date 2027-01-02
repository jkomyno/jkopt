//! Restarted Halpern PDHG for linear and conic programs.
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

mod auto;
#[cfg(feature = "direct")]
mod boost;
mod certificate;
mod conic;
mod control;
#[cfg(feature = "direct")]
mod direct;
mod engine;
mod face;
#[cfg(any(feature = "wgpu", feature = "cuda"))]
mod gpu;
mod hsd;
mod kkt;
mod layer;
pub mod milp;
pub mod misocp;

pub use layer::{LayerError, LayerGradients, LayerOutput, QuadraticLayer};

mod partition;
mod pcg;
#[cfg(feature = "direct")]
mod phase1;
#[cfg(test)]
#[path = "../../benchmarks/harnesses/precision.rs"]
mod precision;
mod presolve;
mod quota;
mod rounding;
mod scaling;
#[cfg(feature = "direct")]
mod sensitivity;
mod simplex;
mod socp_certificate;
mod split;

use core::fmt;
use core::time::Duration;
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;

pub use certificate::Certificate;
use conic::{ConicEngine, LorentzBoost};
pub use control::{Control, Progress};
use engine::{Centered, CpuEngine, Engine, Movement, Steps, block_on};
use kkt::{Kkt, Products};
use scaling::Scaling;
#[cfg(feature = "direct")]
pub use sensitivity::{ProblemTangent, Sensitivity, SensitivityError, SolutionTangent};
pub use simplex::BasisStatus;
pub use socp_certificate::SocpCertificate;
#[cfg(target_family = "wasm")]
use web_time::Instant;

use crate::problem::{Bounds, Problem, ProblemError};
use crate::scalar::Precision;

/// Fraction of the inverse spectral norm used as the step size.
const STEP_SAFETY: f64 = 0.998;
/// Leaves room for the smooth gradient in the Condat–Vũ step condition.
const QUADRATIC_STEP_SAFETY: f64 = 0.8;
/// Power iterations for `‖A‖` of a QP with a diagonal Q.
const DIAGONAL_NORM_PASSES: usize = 200;
/// Restart when the fixed-point error fell to this fraction of its value at the anchor.
const SUFFICIENT_DECAY: f64 = 0.2;
/// Restart at this weaker decay if the error has started to grow again.
const NECESSARY_DECAY: f64 = 0.5;
/// Restart once an epoch is this fraction of all iterations so far.
const ARTIFICIAL_RESTART: f64 = 0.36;
/// Rapidity change of any cone that rebuilds the boosted problem. A cone
/// whose balancing boost is below half of this stays unboosted.
const REBALANCE: f64 = 1.0;
/// The first change of boosts waits for twice this many iterations.
const REBALANCE_START: u64 = 32;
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
    /// Simulate a grid of matrix tiles on one CPU thread.
    /// The simulator allows up to 64 MiB of replicated row and column pointers.
    CpuGrid {
        /// Number of row blocks.
        rows: usize,
        /// Number of column blocks.
        cols: usize,
    },
    /// Distribute tiles over the first `rows * cols` CUDA devices in row-major order.
    /// Multiple devices need NCCL. Only linear programs support grids.
    CudaGrid {
        /// Number of row blocks.
        rows: usize,
        /// Number of column blocks.
        cols: usize,
    },
}

impl fmt::Display for Device {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Cpu => "cpu",
            Self::Wgpu => "wgpu",
            Self::Cuda => "cuda",
            Self::CpuGrid { rows, cols } => return write!(f, "cpu:{rows}x{cols}"),
            Self::CudaGrid { rows, cols } => return write!(f, "cuda:{rows}x{cols}"),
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
    /// objective gap. Defaults to `1e-4`. On nonnegative LPs consisting
    /// of unit-sum equalities, PDHG also checks each sum against one
    /// with this absolute tolerance. See [`Solver::solve`].
    pub tolerance: f64,
    /// Stop after this many iterations. Defaults to no limit.
    /// Each CPU PDHG sweep to repair a quadratic point counts as one step.
    /// MILP search shares this budget across nodes and pricing passes.
    /// Root activation skips propagation and demand pricing when at most
    /// one iteration remains, reserving it for the relaxation.
    pub iteration_limit: u64,
    /// Stop after this much wall-clock time. Defaults to no limit.
    pub time_limit: Option<Duration>,
    /// Iterations between convergence checks. Smaller values react faster
    /// and cost more; each check is about as expensive as two iterations.
    pub check_every: u32,
    /// Threads the CPU device iterates on. Defaults to one; more need the
    /// `threads` feature. Other devices ignore it.
    pub threads: usize,
    /// Handle to cancel the solve and read its progress from another thread.
    /// Defaults to none.
    pub control: Option<Control>,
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
            control: None,
        }
    }
}

/// A setting whose value the solver cannot run with.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SettingsError {
    /// A setting that must be positive and finite is zero, negative,
    /// infinite or NaN.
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
    /// A grid has invalid dimensions, too much pointer replication or multiple host threads.
    InvalidGrid,
    /// The device exists but cannot compute in the requested precision.
    PrecisionUnsupported {
        /// The device that was asked for.
        device: Device,
        /// The precision it cannot compute in.
        precision: Precision,
    },
    /// The requested quadratic or conic engine is unavailable on this grid or thread count.
    ConicDeviceUnsupported,
    /// The objective or cone blocks disagree with the requested problem family.
    ProblemMismatch,
    /// Simplex needs a linear program on one CPU thread in double precision.
    UnsupportedSimplexProblem,
    /// Iteration hooks require a PDHG session.
    #[cfg(feature = "hooks")]
    UnsupportedHook,
    /// The quadratic layer cannot run on this device, thread count or precision.
    UnsupportedLayer,
    /// The combined variable and row count overflows the index type.
    SimplexTooLarge,
    /// The direct solver was requested without the `direct` feature.
    DirectUnavailable,
    /// The direct solver needs a CPU in `f64`, one thread, and no cone blocks.
    UnsupportedDirectProblem,
    /// The direct solver could not factor its system.
    DirectFactorization,
}

impl fmt::Display for SettingsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositive { setting } => write!(f, "setting `{setting}` must be positive and finite"),
            Self::DeviceUnavailable { device: Device::CudaGrid { .. } } => f.write_str(
                "a CUDA grid needs the `cuda` feature, enough NVIDIA devices and NCCL for multiple devices"
            ),
            Self::DeviceUnavailable { device } => write!(
                f,
                "device `{device}` is not available: it needs the `{device}` feature and a matching device"
            ),
            Self::InvalidGrid => {
                f.write_str("a grid needs nonempty tiles, one host thread and at most 64 MiB of replicated pointers on CPU")
            }
            Self::ThreadsUnavailable => {
                f.write_str("more than one thread needs the `threads` feature")
            }
            Self::PrecisionUnsupported { device, precision } => {
                write!(f, "device `{device}` cannot compute in {precision}")
            }
            Self::ConicDeviceUnsupported => {
                f.write_str("unsupported quadratic or conic PDHG device or thread count")
            }
            #[cfg(feature = "hooks")]
            Self::UnsupportedHook => f.write_str("iteration hooks require a PDHG session"),
            Self::UnsupportedLayer => f.write_str("unsupported quadratic layer device, thread count or precision"),
            Self::ProblemMismatch => f.write_str("objective or cones disagree with the requested problem family"),
            Self::UnsupportedSimplexProblem => f.write_str("simplex needs a linear program, one CPU thread and f64"),
            Self::SimplexTooLarge => f.write_str("simplex dimensions overflow the index type"),
            Self::DirectUnavailable => f.write_str("the direct solver needs the `direct` feature"),
            Self::UnsupportedDirectProblem => {
                f.write_str("the direct solver needs one CPU thread, f64, and no cone blocks")
            }
            Self::DirectFactorization => f.write_str("could not factor the direct solver system"),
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
    /// A verified Farkas ray excludes every feasible point.
    Infeasible,
    /// A verified feasible half-line improves the objective without limit.
    Unbounded,
    /// The iteration limit was reached first.
    IterationLimit,
    /// The time limit was reached first.
    TimeLimit,
    /// The caller cancelled the solve through [`Settings::control`].
    Interrupted,
    /// The iteration produced a non-finite value or simplex could not verify
    /// the final basis or certificate. The solver state was reset.
    NumericalError,
    /// The device stopped answering or rejected a kernel. The solver state
    /// was reset.
    DeviceError,
}

/// Relative optimality measures, computed in `f64` on the original problem.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residuals {
    /// Constraint and bound violation, relative to `1 + ‖bounds‖`. Rows are
    /// measured at `x` and at `x` clamped to its variable bounds, so a bound
    /// violation cannot satisfy a row through a large coefficient.
    /// Each row counts once at its larger violation. The result
    /// also includes the maximum individual violation divided by
    /// `1 + |bound| + Σⱼ |aᵢⱼ xⱼ|`, including variable bounds as unit rows.
    /// Cone distances also count relative to one plus the block offset norm.
    pub primal: f64,
    /// Dual infeasibility relative to `1 + ‖c‖` for linear objectives, or
    /// `1 + max(‖c‖, ‖Qx‖, ‖Aᵀy‖)` for quadratic objectives. Also includes
    /// the largest price at an absent variable bound relative to
    /// `1 + max(|cⱼ|, |(Qx)ⱼ|, |(Aᵀy)ⱼ|)`.
    pub dual: f64,
    /// Gap between primal and dual objective, relative to
    /// `1 + |primal| + |dual|`. For quadratic objectives each price's share
    /// of the gap counts at its size, so a violated bound or a price on an
    /// infinite bound cannot offset the rest.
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
    /// The witness for [`Status::Infeasible`] or [`Status::Unbounded`].
    pub certificate: Option<Certificate>,
    /// Primal values, one per variable.
    pub x: Vec<f64>,
    /// Row multipliers. Reduced costs are `c + Qx − Aᵀy`. For minimization a
    /// positive scalar multiplier marks a lower bound and a cone multiplier
    /// belongs to the dual cone.
    pub y: Vec<f64>,
    /// Objective value at `x`.
    pub objective: f64,
    /// Dual objective estimate at the returned point. Simplex can retain
    /// low bits from refining the prices that are rounded away in `y`.
    /// A certified bound requires dual feasibility and, for a quadratic objective, exact
    /// stationarity at `x`.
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

impl Solution {
    fn needs_initial_pricing(&self) -> bool {
        self.iterations == 0
            && self.y.iter().all(|&v| v == 0.)
            && (self.residuals.dual > 0.
                || (self.x.iter().all(|&v| v == 0.)
                    && (self.residuals.primal > 0. || self.residuals.gap > 0.)))
    }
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
    fn update(&mut self, primal_drift: f64, dual_drift: f64, kkt: &Kkt, exact_diagonal: bool) {
        let in_range = |d: f64| d > 1e-16 && d < 1e12;
        // A residual at rounding level says nothing about balance: with every
        // variable boxed, for example, the dual residual is always zero.
        let ratio = kkt.dual / kkt.primal;
        let comparable = kkt.dual > RESIDUAL_NOISE && kkt.primal > RESIDUAL_NOISE;
        let balanced = !comparable || (ratio > 1e-8 && ratio < 1e8);

        // An exact diagonal proximal step can satisfy stationarity
        // while the row residual is still large. Reverting to the best
        // balanced weight on every such restart freezes feasibility
        // progress. Use the measured drifts when both are reliable.
        if in_range(primal_drift) && in_range(dual_drift) && (balanced || exact_diagonal) {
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

    // On a cone or assignment face, dual drift can vanish while rows
    // still need work. A collapsing weight then shrinks every dual
    // step. Once residuals have agreed within a factor of two, keep
    // at least a quarter of that weight while primal error dominates.
    fn protect_feasibility(&mut self, kkt: &Kkt) {
        if self.best.1 <= std::f64::consts::LOG10_2 && kkt.primal > kkt.dual {
            self.value = self.value.max(0.25 * self.best.0);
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
    backend: Backend,
    center: Point,
}

enum Backend {
    Auto,
    // Row and variable bounds determine the graph. Costs only affect
    // the augmenting paths and prices of the next matching.
    Matching(auto::assignment::Graph),
    Pdhg(Pdhg),
    Simplex(simplex::Simplex),
    #[cfg(feature = "direct")]
    Direct(Box<direct::Direct>),
    /// Homogeneous self-dual PDHG; each solve starts from the anchor.
    Hsd,
}

/// A point in original units with multipliers in minimization form.
#[derive(Clone, Default)]
struct Point {
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Point {
    fn zero(problem: &Problem) -> Self {
        Self {
            x: vec![0.0; problem.num_vars()],
            y: vec![0.0; problem.num_rows()],
        }
    }

    fn clear(&mut self) {
        self.x.fill(0.0);
        self.y.fill(0.0);
    }
}

/// Temporary vectors shared by repeated solves of the same matrix.
#[derive(Default)]
struct Workspace {
    cone_prices: Vec<f64>,
    displacement: Point,
    products: Products,
}

struct Pdhg {
    workspace: Workspace,
    scaling: Scaling,
    engine: Box<dyn Engine>,
    /// The step size `η`; the primal and dual steps are `η/ω` and `ηω`.
    step: f64,
    quadratic_norm: f64,
    exact_diagonal: bool,
    /// The quadratic weight of a split quadratic objective.
    split: Option<Box<split::QuadraticWeight>>,
    /// Boosts of the cones the engine iterates on.
    boosts: Vec<LorentzBoost>,
    /// How long scaling and loading the engine took.
    setup: Duration,
    weight: PrimalWeight,
    // The feasibility pump needs a rounding hint after a short pass.
    // Avoid factoring the LP at every restart of a temporary projection.
    #[cfg(feature = "direct")]
    polish_restarts: bool,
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
    /// Grids require a single host thread and nonempty row and column blocks.
    /// See [`Device::CpuGrid`] for the simulator's memory limit.
    /// Quadratic and conic models support one CPU thread or one GPU.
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
        validate_settings(&settings)?;

        let general = problem.quadratic().is_some() || !problem.cones().is_empty();

        if general
            && (settings.threads != 1
                || matches!(
                    settings.device,
                    Device::CpuGrid { .. } | Device::CudaGrid { .. }
                ))
        {
            return Err(SettingsError::ConicDeviceUnsupported);
        }

        let pdhg = Pdhg::new(problem, &settings, Vec::new()).await?;
        Ok(Self::with_pdhg(problem.clone(), settings, pdhg))
    }

    // Consume the temporary LP instead of copying its entire batch.
    fn projection(problem: Problem, settings: Settings, start: Instant) -> Option<Self> {
        debug_assert!(problem.quadratic().is_none() && problem.cones().is_empty());
        validate_settings(&settings).ok()?;
        let pdhg = block_on(Pdhg::new_until(
            &problem,
            &settings,
            Vec::new(),
            Setup::Projection(start),
        ))
        .ok()??;
        Some(Self::with_pdhg(problem, settings, pdhg))
    }

    fn with_pdhg(problem: Problem, settings: Settings, pdhg: Pdhg) -> Self {
        Self {
            center: Point::zero(&problem),
            problem,
            settings,
            backend: Backend::Pdhg(pdhg),
        }
    }

    /// Prepares sparse revised primal and dual simplex for an LP.
    ///
    /// The session reuses its factored basis across changes to bounds and costs.
    /// A pivot or a move to the opposite bound counts as one iteration.
    /// The solver checks the original LP before reporting optimality.
    ///
    /// # Errors
    ///
    /// Rejects invalid settings, non-linear models, devices other than a
    /// single CPU thread in `f64`, and dimensions whose sum overflows `usize`.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    /// let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?;
    /// let lp = Problem::maximize(vec![2., 1.], a,
    ///     Bounds::at_most(vec![3.])?, Bounds::nonnegative(2))?;
    /// let mut solver = Solver::new_simplex(&lp, Settings::default())?;
    /// assert_eq!(solver.solve().status, Status::Optimal);
    /// solver.set_var_bounds(Bounds::new(vec![0., 0.], vec![1., 3.])?)?;
    /// let child = solver.solve();
    /// assert_eq!(child.x, [1., 2.]);
    /// assert_eq!(child.iterations, 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new_simplex(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        auto::validate_lp(problem, &settings)?;
        let simplex = simplex::Simplex::new(problem)?;
        Ok(Self::with_simplex(problem, settings, simplex))
    }

    fn with_simplex(problem: &Problem, settings: Settings, simplex: simplex::Simplex) -> Self {
        Self {
            problem: problem.clone(),
            settings,
            // A simplex session warm starts from its basis.
            center: Point::default(),
            backend: Backend::Simplex(simplex),
        }
    }

    /// Switches an LP session to CPU simplex using its latest primal and dual
    /// point as a hint. Call [`Self::solve`] to repair and verify the basis.
    /// A simplex session keeps its existing basis. The supplied settings
    /// govern setup and subsequent solves with separate budgets. Setup
    /// checks its time limit between passes and column pushes.
    ///
    /// The rank search handles up to 256 interior variables. Feasible unit
    /// boxes with a zero-cost variable and more interior variables can use
    /// sequential column pushes up to 2,048 columns and 4,096 rows. The
    /// return value counts sequential pushes attempted, including any
    /// discarded on fallback. Other large cases use the ordinary basis.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`Self::new_simplex`] without changing the session.
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    /// let p = Problem::minimize(vec![1.], Csr::from_triplets(1, 1, [(0, 0, 1.)])?,
    ///     Bounds::equal_to(vec![0.5])?, Bounds::nonnegative(1))?;
    /// let mut s = Solver::new(&p, Settings::default())?;
    /// s.solve();
    /// s.crossover(Settings::default())?;
    /// assert_eq!(s.solve().status, Status::Optimal);
    /// assert!(s.basis().is_some());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn crossover(&mut self, settings: Settings) -> Result<u64, SettingsError> {
        let mut steps = 0;

        auto::validate_lp(&self.problem, &settings)?;

        if !matches!(self.backend, Backend::Simplex(_)) {
            let start = Instant::now();
            let mut simplex = simplex::Simplex::new(&self.problem)?;
            steps = simplex.crossover(
                &self.problem,
                &self.center,
                settings.iteration_limit,
                || settings.expired(start),
            );
            self.backend = Backend::Simplex(simplex);
        }
        self.settings = settings;

        Ok(steps)
    }

    /// Returns the current simplex basis in variable and row order.
    /// Other methods return `None`. After edits, the next solve reconciles
    /// the nonbasic positions with the new bounds.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{BasisStatus, Bounds, Csr, Problem, Settings, Solver};
    /// let a = Csr::from_triplets(1, 1, [(0, 0, 1.)])?;
    /// let lp = Problem::maximize(vec![1.], a,
    ///     Bounds::at_most(vec![3.])?, Bounds::nonnegative(1))?;
    /// let mut solver = Solver::new_simplex(&lp, Settings::default())?;
    /// solver.solve();
    /// let (variables, rows) = solver.basis().unwrap();
    /// assert_eq!(variables, [BasisStatus::Basic]);
    /// assert_eq!(rows, [BasisStatus::Upper]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn basis(&self) -> Option<(&[BasisStatus], &[BasisStatus])> {
        match &self.backend {
            Backend::Simplex(simplex) => Some(simplex.basis()),
            _ => None,
        }
    }

    /// Prepares a cached sparse direct solver for a bounded LP or convex QP.
    ///
    /// The same factorization is reused across linear objective and bound
    /// updates. The ADMM penalty adapts to the balance of primal and dual
    /// residuals, and the session keeps it for the next solve. The session
    /// has the same solve and warm-start methods as [`Solver::new`].
    ///
    /// Weighted convex regression with free variables and consecutive
    /// second differences first tries a piecewise-linear fit. On other
    /// QPs, after a penalty change and 1,024 iterations, the solver may
    /// try one sparse interior-point refinement within the solve budgets.
    /// Both paths check the result on the original problem.
    ///
    /// # Examples
    /// ```
    /// # #[cfg(feature = "direct")]
    /// # {
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    /// let a = Csr::from_triplets(0, 1, [])?;
    /// let q = Csr::from_triplets(1, 1, [(0, 0, 2.0)])?;
    /// let bounds = Bounds::new(vec![0.0], vec![2.0])?;
    /// let problem = Problem::minimize(vec![-2.0], a, Bounds::free(0), bounds)?
    ///     .with_quadratic(q)?;
    /// let mut solver = Solver::new_direct(&problem, Settings::default())?;
    /// assert_eq!(solver.solve().status, Status::Optimal);
    /// solver.set_objective(vec![-3.0])?;
    /// assert!((solver.solve().x[0] - 1.5).abs() < 1e-3);
    /// # }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Requires the `direct` feature, one CPU thread, `f64`, and a model with
    /// box constraints only. Also fails on invalid settings or if the sparse
    /// factorization fails.
    pub fn new_direct(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        validate_settings(&settings)?;
        #[cfg(feature = "direct")]
        {
            validate_direct(problem, &settings)?;
            let direct = direct::Direct::new(problem)?;
            Ok(Self {
                problem: problem.clone(),
                settings,
                center: Point::zero(problem),
                backend: Backend::Direct(Box::new(direct)),
            })
        }
        #[cfg(not(feature = "direct"))]
        {
            let _ = problem;
            Err(SettingsError::DirectUnavailable)
        }
    }

    /// Prepares homogeneous self-dual PDHG for an LP, after H-PDLP (Lu and
    /// Tang, 2026).
    ///
    /// The method embeds the LP and its dual in one self-dual system with
    /// two extra scalars and runs restarted Halpern PDHG on it. The same
    /// iteration converges to an optimum, a Farkas ray or an improving
    /// recession direction, so it needs no separate infeasibility phase.
    /// Each step costs one product with `A` and one with `Aᵀ`, plus two
    /// scalar root finds. Infeasible and unbounded outcomes carry a
    /// [`Certificate`] that passes [`Certificate::verify`]; an unbounded
    /// one also needs an exactly feasible point. The solver can first
    /// search a smaller recession cone. If the origin projected onto
    /// variable bounds is infeasible, a bounded phase I search tries
    /// to recover a feasible point for a verified improving direction.
    ///
    /// Near convergence, after prolonged moderate residuals, or when
    /// tiny dual residuals accompany primal violations, a bounded simplex
    /// trial can return a more accurate optimum or a verified certificate.
    /// These searches share the iteration and time limits. Every solve
    /// starts from scratch and ignores warm starts.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    ///
    /// // x0 + x1 >= 3 cannot hold with 0 <= x <= 1.
    /// let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)])?;
    /// let p = Problem::minimize(vec![1.0, 1.0], a, Bounds::at_least(vec![3.0])?,
    ///     Bounds::new(vec![0.0; 2], vec![1.0; 2])?)?;
    /// let solution = Solver::new_hsd(&p, Settings::default())?.solve();
    /// assert_eq!(solution.status, Status::Infeasible);
    /// assert!(solution.certificate.is_some_and(|ray| ray.verify(&p)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects invalid settings, quadratic or conic models, devices other
    /// than the CPU, more than one thread and `f32`.
    pub fn new_hsd(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        validate_settings(&settings)?;

        if problem.quadratic().is_some() || !problem.cones().is_empty() {
            return Err(SettingsError::ProblemMismatch);
        }

        if settings.device != Device::Cpu {
            return Err(SettingsError::DeviceUnavailable {
                device: settings.device,
            });
        }
        if settings.precision != Precision::F64 {
            return Err(SettingsError::PrecisionUnsupported {
                device: settings.device,
                precision: settings.precision,
            });
        }

        if settings.threads != 1 {
            return Err(SettingsError::ThreadsUnavailable);
        }

        Ok(Self {
            problem: problem.clone(),
            settings,
            center: Point::zero(problem),
            backend: Backend::Hsd,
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
        let Backend::Pdhg(pdhg) = &mut self.backend else {
            return self.problem.set_objective(objective);
        };

        // A new active face can make a previous balance of primal and
        // dual steps unhelpful across long batches of GPU iterations.
        // Transfer the weight on nearby costs, and always keep the point.
        let reset = self.settings.device != Device::Cpu
            && pdhg.restarted
            && self.problem.quadratic().is_none()
            && self.problem.cones().is_empty()
            && self.problem.num_vars() == objective.len()
            && self.problem.objective() != objective
            && unit_sums(&self.problem)
            && scaling::cosine(self.problem.objective(), &objective).is_none_or(|v| v <= 0.8);
        self.problem.set_objective(objective)?;

        if reset {
            pdhg.weight = PrimalWeight::INITIAL;
        }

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
        self.invalidate_matching();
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
        self.invalidate_matching();
        Ok(())
    }

    fn invalidate_matching(&mut self) {
        if matches!(self.backend, Backend::Matching(_)) {
            self.backend = Backend::Auto;
        }
    }

    /// Starts the next solve from `x` and `y`, given in the units and sign
    /// conventions of [`Solution`]. Simplex retains its basic columns and
    /// selects the nearest finite bounds for nonbasic variables and row
    /// activities using `x`. It recomputes prices from the basis.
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
        if let Backend::Simplex(simplex) = &mut self.backend {
            simplex.warm_start(&self.problem, x);
            return Ok(());
        }
        let sign = self.problem.sense().sign();
        self.center.x.copy_from_slice(x);

        for (center, y) in self.center.y.iter_mut().zip(y) {
            *center = sign * y;
        }
        Ok(())
    }

    /// Stops at optimality to the requested tolerance, a verified infeasibility or unboundedness certificate,
    /// a limit or an error. See [`Status`] for the possible outcomes.
    ///
    /// On a single CPU thread in double precision, a diagonal quadratic
    /// objective without rows can be minimized coordinate by coordinate
    /// before iteration. The solver checks the result in original units.
    ///
    /// For LPs with at most 256 rows and columns, a large coefficient or
    /// endpoint can obscure violations in other rows. A CPU simplex check
    /// shares the remaining time and iteration budget in this case and
    /// when an initial point has zero prices and a dual violation or
    /// the origin has a nonzero residual. PDHG
    /// may also use the check on a bounded box when the gap, including
    /// priced row violations, exceeds tolerance on a single objective scale.
    ///
    /// For nonnegative LPs where every row normalizes to a sum of
    /// variables equal to one, PDHG checks the absolute mass error of
    /// each row and applies an additional objective check on a single
    /// objective scale. The reported [`Residuals`] retain their relative
    /// definitions. A limit can stop the solve before these extra checks pass.
    ///
    /// When single-precision PDHG reaches a time or iteration limit,
    /// it returns the checked point with the smallest maximum residual
    /// measured in original units. The reported counts include later work.
    /// The extra assignment checks still apply before reporting optimality.
    ///
    /// At a limit, double-precision CPU PDHG for split QPs can also check
    /// the last restart's prices at the final primal point. It reports those
    /// prices only if they lower the dual residual without increasing the
    /// normwise dual error or the gap. This final check counts toward solve
    /// time and leaves the status unchanged.
    ///
    /// PDHG resumes from the last checked point and the adapted primal weight,
    /// even if an earlier point had the best residual. Use [`Self::warm_start`]
    /// to resume from that earlier point. Data updates keep the warm start.
    /// Simplex retains its basis. An optimal start returns without iterating.
    ///
    /// # Panics
    ///
    /// On `wasm32`, when the device is a GPU: waiting for one there cannot
    /// block. Use [`solve_async`](Self::solve_async).
    pub fn solve(&mut self) -> Solution {
        self.solve_reusing(Default::default())
    }

    fn solve_reusing(&mut self, storage: (Vec<f64>, Vec<f64>)) -> Solution {
        // Simplex LPs never wait on a device and cannot have a diagonal
        // quadratic objective. They need no executor or thread waker.
        let Backend::Simplex(simplex) = &mut self.backend else {
            return block_on(self.solve_async());
        };

        let start = Instant::now();
        let solution = simplex.solve_reusing(&self.problem, &self.settings, start, 0, storage);
        self.finish(solution, start)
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
        let solution = self.run().await;
        self.finish(solution, start)
    }

    /// Observes projected primal points during a PDHG solve.
    ///
    /// The callback borrows the original-unit coordinates and receives the
    /// one-based step number. CPU engines call once per step. Accelerators
    /// report the final step of each downloaded batch. A warm optimum emits
    /// nothing. Candidates can be infeasible. Polishing and simplex fallback
    /// are outside the trace. Callback time counts against the solve budget.
    ///
    /// Return false to interrupt and retain the last evaluated point.
    ///
    /// # Errors
    ///
    /// Returns [`SettingsError::UnsupportedHook`] for other backends.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver};
    /// let p = Problem::minimize(vec![1.], Csr::from_triplets(1,1,[(0,0,1.)])?,
    ///     Bounds::at_least(vec![2.])?, Bounds::nonnegative(1))?;
    /// let mut solver = Solver::new(&p, Settings::default())?;
    /// let mut trace = Vec::new();
    /// solver.solve_with_hook(|step, x| { trace.push((step, x[0])); true })?;
    /// assert_eq!(trace[0].0, 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Panics
    ///
    /// A browser GPU cannot block. Use [`Self::solve_with_hook_async`] there.
    #[cfg(feature = "hooks")]
    pub fn solve_with_hook(
        &mut self,
        hook: impl FnMut(u64, &[f64]) -> bool,
    ) -> Result<Solution, SettingsError> {
        block_on(self.solve_with_hook_async(hook))
    }

    /// Async form of [`Self::solve_with_hook`], including browser GPU sessions.
    ///
    /// # Errors
    ///
    /// Returns [`SettingsError::UnsupportedHook`] for non-PDHG sessions.
    #[cfg(feature = "hooks")]
    pub async fn solve_with_hook_async(
        &mut self,
        mut hook: impl FnMut(u64, &[f64]) -> bool,
    ) -> Result<Solution, SettingsError> {
        // A hook requests the ordinary PDHG trajectory even if a QP
        // session deferred loading its engine for a preliminary solve.
        #[cfg(not(feature = "direct"))]
        if matches!(self.backend, Backend::Auto)
            && self.problem.quadratic().is_some()
            && self.problem.cones().is_empty()
        {
            self.backend =
                Backend::Pdhg(Pdhg::new(&self.problem, &self.settings, Vec::new()).await?);
        }
        if matches!(self.backend, Backend::Pdhg(_))
            && let Some(solution) = self.solve_diagonal_box()
        {
            return Ok(self.finish(solution, Instant::now()));
        }
        let Backend::Pdhg(pdhg) = &mut self.backend else {
            return Err(SettingsError::UnsupportedHook);
        };

        let start = Instant::now();
        let solution = pdhg
            .solve_inner(
                &self.problem,
                &self.settings,
                &mut self.center,
                start,
                0,
                Some(&mut hook),
            )
            .await;
        Ok(self.finish(solution, start))
    }

    fn finish(&mut self, mut solution: Solution, start: Instant) -> Solution {
        self.check_scaled_lp(&mut solution, start);

        // Methods treat a cancellation as an expired time limit.
        if solution.status == Status::TimeLimit && self.settings.interrupted() {
            solution.status = Status::Interrupted;
        }
        self.settings.report(solution.iterations);

        solution
    }

    // A small relative residual can hide a material row violation when
    // rounding the activity alone costs more than the requested tolerance.
    // Limit extra host factor storage to small LPs, leaving the session's
    // chosen backend available for subsequent edits.
    fn check_scaled_lp(&mut self, solution: &mut Solution, start: Instant) {
        let p = &self.problem;
        let tol = self.settings.tolerance;

        if solution.status != Status::Optimal
            || matches!(self.backend, Backend::Simplex(_))
            || p.num_vars() > 256
            || p.num_rows() > 256
            || p.quadratic().is_some()
            || !p.cones().is_empty()
        {
            return;
        }
        let rows = p.row_bounds();
        let threshold = tol / (8. * f64::EPSILON);
        // Coupled rows can turn a small miss at a zero endpoint into
        // a material objective error. The violated row need not be the
        // one that triggers the scale check.
        let scaled = rows
            .lower()
            .iter()
            .chain(rows.upper())
            .chain(p.constraints().values())
            .any(|v| v.is_finite() && v.abs() > threshold);

        let target = tol / simplex::SCALED_MARGIN;
        let suspect = solution.needs_initial_pricing()
            || (scaled
                && (0..p.num_rows())
                    .any(|i| certificate::row_violation(p, rows, i, &solution.x) > target));

        if !suspect
            && (!matches!(self.backend, Backend::Pdhg(_))
                || solution.iterations == 0
                || !self.needs_objective_polish(solution))
        {
            return;
        }

        if solution.iterations >= self.settings.iteration_limit {
            if suspect {
                solution.status = Status::IterationLimit;
            }
        } else if self.settings.expired(start) {
            if suspect {
                solution.status = Status::TimeLimit;
            }
        } else {
            let mut basis = simplex::Simplex::new(p).expect("bounded dimension");
            let mut polished = basis.solve_after(p, &self.settings, start, solution.iterations);

            if !suspect
                && matches!(
                    polished.status,
                    Status::TimeLimit | Status::IterationLimit | Status::NumericalError
                )
            {
                // Optional polishing keeps the first point that met the
                // documented KKT test. Count all work against the budget.
                solution.iterations = polished.iterations;
            } else if matches!(polished.status, Status::TimeLimit | Status::IterationLimit) {
                // A suspect row still needs a successful recheck.
                solution.status = polished.status;
                solution.iterations = polished.iterations;
            } else {
                polished.restarts = solution.restarts;
                *solution = polished;
                self.keep_point(solution);
            }
        }

        solution.solve_time = start.elapsed();
    }

    // A feasible point can meet the symmetric gap test yet miss the
    // same tolerance relative to the optimum alone. Price each row
    // violation separately to guard against cancellation in the gap.
    fn needs_objective_polish(&self, solution: &Solution) -> bool {
        let p = &self.problem;
        let vars = p.var_bounds();

        if !vars
            .lower()
            .iter()
            .chain(vars.upper())
            .all(|v| v.is_finite())
        {
            return false;
        }

        let (a, b) = (solution.objective, solution.dual_objective);
        let allowed = self.settings.tolerance * a.abs().min(b.abs()).max(1.);
        let mut error = (a - b).abs();

        if solution.residuals.primal > 0. && error <= allowed {
            for (i, price) in solution.y.iter().enumerate() {
                error +=
                    price.abs() * certificate::row_violation(p, p.row_bounds(), i, &solution.x);
            }
        }

        error > allowed
    }

    fn keep_point(&mut self, solution: &Solution) {
        if matches!(
            solution.status,
            Status::NumericalError | Status::DeviceError
        ) {
            self.center.clear();
        } else {
            self.center.x.copy_from_slice(&solution.x);
            let sign = self.problem.sense().sign();

            for (center, y) in self.center.y.iter_mut().zip(&solution.y) {
                *center = sign * y;
            }
        }
    }

    async fn run(&mut self) -> Solution {
        if let Some(solution) = self.solve_diagonal_box() {
            return solution;
        }

        match &mut self.backend {
            Backend::Auto if !self.problem.cones().is_empty() => self.solve_socp().await,
            Backend::Auto | Backend::Matching(_) => self.solve_auto().await,
            Backend::Simplex(simplex) => simplex.solve(&self.problem, &self.settings),
            Backend::Pdhg(pdhg) => {
                pdhg.solve(
                    &self.problem,
                    &self.settings,
                    &mut self.center,
                    Instant::now(),
                    0,
                )
                .await
            }
            #[cfg(feature = "direct")]
            Backend::Direct(direct) => {
                let solution = direct.solve(&self.problem, &self.settings, &mut self.center);

                self.keep_point(&solution);
                solution
            }
            Backend::Hsd => hsd::solve(&self.problem, &self.settings, Instant::now()),
        }
    }
}

#[cfg(feature = "direct")]
fn validate_direct(problem: &Problem, settings: &Settings) -> Result<(), SettingsError> {
    if settings.device != Device::Cpu
        || settings.precision != Precision::F64
        || settings.threads != 1
        || !problem.cones().is_empty()
    {
        return Err(SettingsError::UnsupportedDirectProblem);
    }
    Ok(())
}

fn validate_settings(settings: &Settings) -> Result<(), SettingsError> {
    // An infinite tolerance would report any finite point as optimal.
    if !(settings.tolerance.is_finite() && settings.tolerance > 0.0) {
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
    Ok(())
}

// An assignment is a collection of probability vectors. Each row, even
// after rescaling, prescribes one unit of mass. Recheck after bound edits.
fn unit_sums(problem: &Problem) -> bool {
    let rows = problem.row_bounds();
    !rows.is_empty()
        && rows.lower() == rows.upper()
        && rows
            .lower()
            .iter()
            .enumerate()
            .all(|(i, &b)| b != 0. && problem.constraints().row(i).1.iter().all(|&a| a == b))
        && problem.var_bounds().lower().iter().all(|&l| l >= 0.)
}

// The relative row denominator is about three even for a unit row.
// Also price mass errors individually so they cannot cancel in the gap.
fn unit_sum_accuracy(
    problem: &Problem,
    point: &Point,
    kkt: &Kkt,
    products: &Products,
    tolerance: f64,
) -> bool {
    let (p, d) = (kkt.primal_objective, kkt.dual_objective);
    let allowed = tolerance * p.abs().min(d.abs()).max(1.);
    let mut error = (p - d).abs();
    let sign = problem.sense().sign();

    for (i, &b) in problem.row_bounds().lower().iter().enumerate() {
        let mut mass = certificate::Dot::default();
        let mut deficit = 0_f64;

        // A negative reduced cost at an infinite upper bound contributes
        // nothing to d. Each feasible row carries one unit, so its largest
        // such deficit covers the whole row. Overlap is conservative.
        for &j in problem.constraints().row(i).0 {
            let j = j as usize;
            mass.accumulate(1., point.x[j]);

            if problem.var_bounds().upper()[j].is_infinite() {
                deficit = deficit.max(products.aty[j] - sign * problem.objective()[j]);
            }
        }
        let miss = mass.bound_residual(1., 1.).abs();

        if miss > tolerance {
            return false;
        }
        error += (point.y[i] * b).abs() * miss + deficit;
    }
    error.is_finite() && error <= allowed
}

// A short heuristic projection has a safe norm bound from scaling.
// Other sessions also estimate the norm for a potentially larger step.
#[derive(Clone, Copy)]
enum Setup {
    Standard,
    Fallback(Instant),
    Projection(Instant),
}

impl Pdhg {
    /// Scales `problem` after applying `boosts`, and loads the engine.
    async fn new(
        problem: &Problem,
        settings: &Settings,
        boosts: Vec<LorentzBoost>,
    ) -> Result<Self, SettingsError> {
        Ok(Self::new_until(problem, settings, boosts, Setup::Standard)
            .await?
            .expect("initial setup has no running deadline"))
    }

    // Internal solves include setup in their running clock.
    // A stopped setup has no usable engine and leaves the center intact.
    async fn new_until(
        problem: &Problem,
        settings: &Settings,
        mut boosts: Vec<LorentzBoost>,
        setup: Setup,
    ) -> Result<Option<Self>, SettingsError> {
        let start = Instant::now();
        let expired = || match setup {
            Setup::Standard => false,
            Setup::Fallback(t) | Setup::Projection(t) => settings.expired(t),
        };

        let general = problem.quadratic().is_some() || !problem.cones().is_empty();
        let Some((scaling, matrix)) = LorentzBoost::scaled(&boosts, problem).or_else(|| {
            boosts.clear();
            Scaling::from_owned_until(
                problem.constraints().clone(),
                problem.row_bounds(),
                problem.objective(),
                problem.cones(),
                expired,
            )
        }) else {
            return Ok(None);
        };

        let quadratic = problem
            .quadratic()
            .map(|q| scaling.quadratic(q, problem.sense().sign()));
        // A diagonal Q without cones takes the exact proximal step on the
        // CPU, which needs neither the linearization's step cap nor its
        // weaker averagedness, so it runs as an LP would.
        let diagonal = quadratic
            .as_ref()
            .filter(|_| problem.cones().is_empty() && settings.device == Device::Cpu)
            .and_then(diagonal_curvature);
        let general = general && diagonal.is_none();
        let quadratic = quadratic.filter(|_| diagonal.is_none());
        // Any other Q without cones is split with an auxiliary variable on
        // the CPU. Cones and accelerators keep the linearized step.
        let split = quadratic
            .as_ref()
            .filter(|_| problem.cones().is_empty() && settings.device == Device::Cpu)
            .map(|q| Box::new(split::QuadraticWeight::new(&matrix, q)));

        let mut transpose = None;
        let norm = if matches!(setup, Setup::Projection(_)) {
            // The final absolute-sum scaling bounds the norm by one.
            // Estimating a tighter step can cost more than a short
            // projection, which only proposes a point for verification.
            1.0
        } else if split.is_some() {
            0.0
        } else if diagonal.is_some() {
            // Bound the setup a diagonal QP adds to the solve time. The
            // row and column sum bound is safe when the iteration stalls.
            scaling::power_iteration(&matrix, DIAGONAL_NORM_PASSES)
                .unwrap_or_else(|| scaling::spectral_bound(&matrix))
        } else if quadratic.is_some() {
            scaling::spectral_bound(&matrix)
        } else {
            // The f64 CPU engine can keep both matrices after norm estimation.
            if expired() {
                return Ok(None);
            }

            let at = matrix.transpose();
            // Limit repeated work during cone rebalancing.
            let passes = if !problem.cones().is_empty() && matrix.nnz() >= 4096 {
                32
            } else {
                scaling::norm_passes(&matrix)
            };

            let norm = scaling::power_iteration_on(&matrix, &at, passes, expired).unwrap_or(1.0);

            if settings.device == Device::Cpu && settings.precision == Precision::F64 {
                transpose = Some(at);
            }

            norm
        };

        if expired() {
            return Ok(None);
        }

        let quadratic_norm = quadratic
            .as_ref()
            .filter(|_| split.is_none())
            .map_or(0.0, |q| {
                // The maximum absolute row sum bounds the norm of a symmetric Q.
                (0..q.nrows())
                    .map(|row| q.row(row).1.iter().map(|value| value.abs()).sum::<f64>())
                    .fold(0.0, f64::max)
            });

        let safety = if quadratic.is_some() {
            QUADRATIC_STEP_SAFETY
        } else {
            STEP_SAFETY
        };
        let step = match &split {
            Some(split) => split.step(),
            None if norm > 0.0 => safety / norm,
            None => 1.0,
        };

        let engine: Box<dyn Engine> = match (general, settings.device, settings.precision) {
            (_, Device::Cpu, Precision::Mixed) => {
                return Err(SettingsError::PrecisionUnsupported {
                    device: settings.device,
                    precision: settings.precision,
                });
            }
            (true, Device::Cpu, Precision::F32)
                if let Some(q) = &quadratic
                    && split.is_some() =>
            {
                Box::new(split::SplitEngine::<f32>::new(matrix.cast(), q.cast()))
            }
            (true, Device::Cpu, Precision::F64)
                if split.is_some()
                    && let Some(q) = quadratic =>
            {
                Box::new(split::SplitEngine::new(matrix, q))
            }
            (true, Device::Cpu, Precision::F32) => Box::new(ConicEngine::<f32>::new(
                matrix.cast(),
                quadratic.as_ref().map(crate::Csr::cast),
                problem.cones(),
            )),
            (true, Device::Cpu, Precision::F64) => Box::new(ConicEngine::with_transpose(
                transpose.unwrap_or_else(|| matrix.transpose()),
                matrix,
                quadratic,
                problem.cones(),
            )),
            (false, Device::Cpu, Precision::F32) => {
                let engine = CpuEngine::<f32>::new(&matrix, settings.threads)?;
                Box::new(match &diagonal {
                    Some(q) => engine.with_curvature(q),
                    None => engine,
                })
            }
            (false, Device::Cpu, Precision::F64) => {
                let at = transpose.unwrap_or_else(|| matrix.transpose());
                let engine = CpuEngine::from_scaled(matrix, at, settings.threads)?;
                Box::new(match &diagonal {
                    Some(q) => engine.with_curvature(q),
                    None => engine,
                })
            }
            (false, device @ (Device::CpuGrid { .. } | Device::CudaGrid { .. }), precision) => {
                if settings.threads != 1 {
                    return Err(SettingsError::InvalidGrid);
                }

                partition::engine(&matrix, device, precision).await?
            }
            #[cfg(any(feature = "wgpu", feature = "cuda"))]
            (_, device, precision) => {
                gpu::engine(
                    &matrix,
                    quadratic.as_ref(),
                    problem.cones(),
                    device,
                    precision,
                )
                .await?
            }
            #[cfg(not(any(feature = "wgpu", feature = "cuda")))]
            (_, device, _) => return Err(SettingsError::DeviceUnavailable { device }),
        };

        if expired() {
            return Ok(None);
        }

        Ok(Some(Self {
            workspace: Workspace::default(),
            scaling,
            engine,
            step,
            quadratic_norm,
            exact_diagonal: diagonal.is_some(),
            split,
            boosts,
            setup: start.elapsed(),
            weight: PrimalWeight::INITIAL,
            #[cfg(feature = "direct")]
            polish_restarts: true,
            restarted: false,
        }))
    }

    /// Scales and loads `problem` again with `boosts`, keeping the primal
    /// weight.
    async fn rebuild(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        boosts: Vec<LorentzBoost>,
    ) -> Result<(), SettingsError> {
        let fresh = Self::new(problem, settings, boosts).await?;

        *self = Self {
            weight: self.weight,
            restarted: self.restarted,
            ..fresh
        };
        Ok(())
    }

    async fn solve(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        center: &mut Point,
        start: Instant,
        iterations: u64,
    ) -> Solution {
        self.solve_inner(
            problem,
            settings,
            center,
            start,
            iterations,
            #[cfg(feature = "hooks")]
            None::<fn(u64, &[f64]) -> bool>,
        )
        .await
    }

    async fn solve_inner(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        center: &mut Point,
        start: Instant,
        mut iterations: u64,
        #[cfg(feature = "hooks")] mut hook: Option<impl FnMut(u64, &[f64]) -> bool>,
    ) -> Solution {
        // The engine writes corrections here. Each KKT check restores
        // the point to original units in place.
        let mut candidate = Point::zero(problem);
        // Take ownership across awaits. A cancelled future leaves an empty
        // workspace, which the next solve can safely grow from scratch.
        let mut workspace = core::mem::take(&mut self.workspace);

        let mut restarts = 0_u32;
        let mut epoch_iterations = 0_u64;
        let mut unmeasured = 0;
        let poll_cone_steps = (settings.time_limit.is_some() || settings.control.is_some())
            && settings.device == Device::Cpu
            && problem.quadratic().is_none()
            && !problem.cones().is_empty();

        // Fixed-point error at the start of the epoch and at the previous
        // check; `None` until the first step of an epoch has measured it.
        let mut epoch_error: Option<(f64, f64)> = None;
        let mut refinement: Option<Box<dyn Engine>> = None;
        // Iterations at the last change of boosts; each change waits until
        // the iteration count has doubled.
        let mut rebalanced = REBALANCE_START;
        let mut since_rebalance = start;
        let linear = problem.quadratic().is_none() && problem.cones().is_empty();
        let unit = linear && unit_sums(problem);
        let accepted = |point: &Point, measured: &Kkt, products: &Products| {
            measured.worst() <= settings.tolerance
                && (!unit
                    || unit_sum_accuracy(problem, point, measured, products, settings.tolerance))
        };

        #[cfg(feature = "direct")]
        let mut boost = boost::Boost::default();
        // A previous solve already supplied a center. Let its first restart
        // use refinement without waiting for a fresh identification period.
        let warm = self.restarted;
        #[cfg(feature = "direct")]
        let mut tried_phase_one = false;
        // CPU engines expose individual steps. On the GPU an early
        // restart can be the only one with a nonzero price difference.
        let mut next_drift = if settings.device == Device::Cpu {
            64
        } else {
            0
        };

        let mut next_displacement = 0;

        if linear {
            self.scaling
                .scale_lp_costs(problem.objective(), problem.var_bounds());
        }
        let mut certificate = if problem.cones().is_empty() {
            presolve::inspect(problem, center, settings, start)
        } else {
            None
        };

        // A boost mixes free variables only, and the bounds may have changed
        // since an earlier solve chose it.
        let lost = !self.boosts.iter().all(|boost| boost.applies(problem))
            && self.rebuild(problem, settings, Vec::new()).await.is_err();

        let mut kkt =
            self.evaluate_candidate(problem, center, &mut candidate, &mut workspace.products);

        // The reported gap divides by the sum of both objective magnitudes.
        // Once feasible, allow a short extension to meet the same tolerance
        // relative to the larger objective alone. Keep the verified fallback.
        let mut fallback = None;
        let mut best: Option<(Point, Kkt)> = None;
        let mut center_dual = f64::INFINITY;
        let mut stop = settings.iteration_limit;
        let mut tried_repair = false;
        #[cfg_attr(not(feature = "hooks"), allow(unused_labels))]
        let mut status = 'solve: loop {
            if lost {
                break Status::DeviceError;
            }

            if let Some(proof) = &certificate {
                break proof.status();
            }

            if !kkt.worst().is_finite() {
                break Status::NumericalError;
            }

            if accepted(&candidate, &kkt, &workspace.products) {
                let (p, d) = (kkt.primal_objective, kkt.dual_objective);

                if !cfg!(feature = "direct")
                    || !linear
                    || iterations == 0
                    || (p - d).abs() <= settings.tolerance * (1.0 + p.abs().max(d.abs()))
                {
                    break Status::Optimal;
                }
                if fallback.is_none() {
                    stop = stop.min(iterations.saturating_add((iterations / 8).min(2048)));
                    fallback = Some((candidate.clone(), kkt));
                }
            }

            settings.report(iterations);

            if iterations >= stop {
                break Status::IterationLimit;
            }

            if settings.expired(start) {
                break Status::TimeLimit;
            }

            if settings.precision == Precision::F32 {
                if let Some((point, previous)) = &mut best {
                    if kkt.worst() < previous.worst() {
                        point.x.copy_from_slice(&candidate.x);
                        point.y.copy_from_slice(&candidate.y);
                        *previous = kkt;
                    }
                } else {
                    best = Some((candidate.clone(), kkt));
                }
            }

            if !tried_repair
                && iterations >= 4
                && settings.device == Device::Cpu
                && problem.quadratic().is_some()
                && problem.cones().is_empty()
                && kkt.global_primal <= settings.tolerance
                && kkt.primal > settings.tolerance
                && kkt.dual <= settings.tolerance
                && kkt.gap <= settings.tolerance
            {
                tried_repair = true;

                if let Some((x, measured)) =
                    simplex::repair_qp(problem, &candidate, settings, start, &mut iterations)
                {
                    candidate.x = x;
                    kkt = measured;
                    break Status::Optimal;
                }

                continue;
            }

            if epoch_iterations == 0 {
                // Start an epoch at the candidate just evaluated.
                center_dual = kkt.dual;

                // A cone projection subtracts the dual center after computing
                // a full norm. In f32 that subtraction loses corrections at
                // the scale of one ulp of the center. Finish the tight tail
                // in f64, retaining the same step bound and iteration budget.
                if !problem.cones().is_empty()
                    && settings.precision == Precision::F32
                    && settings.tolerance < 1e-6
                    // A boost can magnify a small dual correction back
                    // into a large original-unit residual. Once primal
                    // feasible, let double precision recover those prices.
                    && (kkt.worst() <= 1e-5 || (!self.boosts.is_empty() && kkt.primal <= 1e-5))
                    && refinement.is_none()
                {
                    let Some(matrix) = LorentzBoost::matrix(&self.boosts, problem.constraints())
                    else {
                        break Status::NumericalError;
                    };
                    let matrix = self.scaling.constraints(matrix);

                    let q = problem
                        .quadratic()
                        .map(|q| self.scaling.quadratic(q, problem.sense().sign()));
                    refinement = Some(Box::new(ConicEngine::<f64>::new(
                        matrix,
                        q,
                        problem.cones(),
                    )));
                }
                self.recenter(
                    problem,
                    center,
                    &mut candidate,
                    &mut workspace,
                    refinement.as_mut(),
                );
                epoch_error = None;
            }
            // Checks are spaced geometrically at the start of an epoch, so a
            // solve that starts close to optimal finds out quickly, and then
            // settle at the configured spacing.
            let batch = match epoch_error {
                None => 1,
                Some(_) => {
                    let spacing = u64::from(settings.check_every);
                    epoch_iterations
                        .next_power_of_two()
                        .clamp(FIRST_CHECK.min(spacing), spacing)
                }
            }
            .min(stop - iterations);

            let steps = self.steps();
            // Only the movement from step one drives the first restart.
            // Submit it with the following batch when the device can keep
            // both reductions resident. Respect the last single-step limit.
            let remaining = stop - iterations;
            let paired = if epoch_error.is_none() && remaining > 1 {
                let following = FIRST_CHECK
                    .min(u64::from(settings.check_every))
                    .min(remaining - 1);

                #[allow(clippy::cast_possible_truncation)]
                match refinement
                    .as_mut()
                    .unwrap_or(&mut self.engine)
                    .advance_epoch(steps, following as u32)
                {
                    Some(pending) => Some((following + 1, pending.await)),
                    None => None,
                }
            } else {
                None
            };

            let (batch, movement) = match paired {
                Some((count, result)) => {
                    let Ok([initial, last]) = result else {
                        break Status::DeviceError;
                    };
                    let error = self.fixed_point_error(steps, initial);

                    if !error.is_finite() {
                        break Status::NumericalError;
                    }
                    epoch_error = Some((error, error));

                    (count, last)
                }
                #[cfg(feature = "hooks")]
                None if hook.is_some()
                    && matches!(settings.device, Device::Cpu | Device::CpuGrid { .. }) =>
                {
                    let observe = hook.as_mut().expect("checked above");
                    let mut step = 0;
                    let last = loop {
                        step += 1;
                        let Some(movement) = refinement
                            .as_mut()
                            .unwrap_or(&mut self.engine)
                            .observed_step(steps, step == batch, &mut workspace.displacement.x)
                        else {
                            break 'solve Status::DeviceError;
                        };
                        self.restore_primal(problem, center, &mut workspace.displacement.x);

                        if !observe(iterations + step, &workspace.displacement.x) {
                            iterations += step;
                            break 'solve Status::Interrupted;
                        }

                        if step == batch {
                            break movement;
                        }
                    };
                    (batch, last)
                }
                None => {
                    let engine = refinement.as_mut().unwrap_or(&mut self.engine);

                    #[allow(clippy::cast_possible_truncation)]
                    let count = batch as u32;
                    let timed = if poll_cone_steps {
                        engine.advance_until(steps, count, &|| settings.expired(start))
                    } else {
                        None
                    };

                    let last = match timed {
                        Some(engine::TimedBatch::Measured(last)) => last,
                        Some(engine::TimedBatch::Stopped(done)) => {
                            unmeasured = done;
                            break Status::TimeLimit;
                        }
                        None => {
                            let Ok(last) = engine.advance(steps, count).await else {
                                break Status::DeviceError;
                            };
                            last
                        }
                    };
                    (batch, last)
                }
            };

            iterations += batch;

            #[cfg(feature = "hooks")]
            if let Some(observe) = &mut hook
                && !matches!(settings.device, Device::Cpu | Device::CpuGrid { .. })
            {
                refinement
                    .as_ref()
                    .unwrap_or(&self.engine)
                    .read_candidate(&mut workspace.displacement.x, &mut workspace.displacement.y);
                self.restore_primal(problem, center, &mut workspace.displacement.x);

                if !observe(iterations, &workspace.displacement.x) {
                    break Status::Interrupted;
                }
            }

            epoch_iterations += batch;
            let error = self.fixed_point_error(steps, movement);

            if !error.is_finite() {
                break Status::NumericalError;
            }
            let Some((at_start, previous)) = epoch_error else {
                // The first step only measures the error at the epoch start.
                epoch_error = Some((error, error));

                if iterations >= stop {
                    refinement
                        .as_ref()
                        .unwrap_or(&self.engine)
                        .read_candidate(&mut candidate.x, &mut candidate.y);
                    kkt = self.evaluate_candidate(
                        problem,
                        center,
                        &mut candidate,
                        &mut workspace.products,
                    );
                }

                continue;
            };

            #[allow(clippy::cast_precision_loss)]
            let restart = !self.restarted
                || error <= SUFFICIENT_DECAY * at_start
                || (error <= NECESSARY_DECAY * at_start && error > previous)
                || epoch_iterations as f64 >= ARTIFICIAL_RESTART * iterations as f64;

            refinement
                .as_ref()
                .unwrap_or(&self.engine)
                .read_candidate(&mut candidate.x, &mut candidate.y);
            // The restart uses scaled movement. Measure before restoring the point.
            let restart_drift =
                restart.then(|| (scaling::norm(&candidate.x), scaling::norm(&candidate.y)));

            kkt = self.evaluate_candidate(problem, center, &mut candidate, &mut workspace.products);

            // Sample signed steps independently of restarts. Also try
            // the longer drift on restart when a single step is noisy.
            // Geometric spacing amortizes the exact products.
            let sample = iterations >= next_displacement
                && (settings.device == Device::Cpu || refinement.is_some());
            let drift = restart && iterations >= next_drift;

            if !linear
                && (sample || drift)
                && kkt.worst() > settings.tolerance
                && !settings.expired(start)
            {
                let step = &mut workspace.displacement;
                let expired = || settings.expired(start);
                let probe = |step: &mut Point| {
                    certificate::from_step(
                        problem,
                        step,
                        center,
                        &candidate,
                        kkt.primal > settings.tolerance,
                        expired,
                    )
                };

                if sample {
                    next_displacement = iterations.saturating_mul(2);

                    if refinement
                        .as_ref()
                        .unwrap_or(&self.engine)
                        .read_displacement(&mut step.x, &mut step.y)
                    {
                        self.scaling.to_original(&mut step.x, &mut step.y);
                        LorentzBoost::columns(&self.boosts, &mut step.x, false);
                        LorentzBoost::rows(&self.boosts, &mut step.y, false);
                        certificate = probe(step);
                    }
                }

                // A restart uses only the candidate already on the host.
                // This is the only probe needed on GPU engines.
                if drift && certificate.is_none() && !expired() {
                    next_drift = iterations.saturating_mul(2);

                    for ((v, a), b) in step.x.iter_mut().zip(&candidate.x).zip(&center.x) {
                        *v = a - b;
                    }

                    for ((v, a), b) in step.y.iter_mut().zip(&candidate.y).zip(&center.y) {
                        *v = a - b;
                    }
                    certificate = probe(step);
                }

                if expired() {
                    certificate = None;
                } else if certificate.is_some() {
                    continue;
                }
            }

            if let Some((primal_drift, mut dual_drift)) = restart_drift {
                if linear {
                    certificate = certificate::detect(problem, center, &candidate.x, &candidate.y);

                    #[cfg(feature = "direct")]
                    if certificate.is_none()
                        && !tried_phase_one
                        && iterations >= 4096
                        && kkt.gap > 0.9
                    {
                        tried_phase_one = true;
                        certificate = phase1::recover(problem, settings, start);
                    }
                    if certificate.is_some() {
                        continue;
                    }

                    #[cfg(feature = "direct")]
                    if self.polish_restarts
                        && (warm || iterations >= 64)
                        && kkt.worst() > settings.tolerance
                        && let Some(point) = boost.attempt(
                            problem,
                            &candidate,
                            &workspace.products,
                            &self.scaling,
                            settings,
                            start,
                        )
                    {
                        let mut trial = Products::default();
                        let measured = kkt::evaluate(problem, &point.x, &point.y, &mut trial);

                        if accepted(&point, &measured, &trial) {
                            candidate = point;
                            kkt = measured;
                            break Status::Optimal;
                        }
                    }
                }

                if let Some(split) = &mut self.split {
                    // Balance x against (w, y) in the split metric: the
                    // quadratic weight first, then ω at the new weight
                    // (eq. 29), then the step size that weight allows.
                    let auxiliary_sq = self.engine.auxiliary_drift_sq();
                    split.update(primal_drift, auxiliary_sq.sqrt(), dual_drift);
                    let delta = split.delta();
                    dual_drift = (auxiliary_sq / delta + delta * dual_drift.powi(2)).sqrt();
                    self.step = split.step();
                }
                // A cone projection can drop the last rounded dual price
                // to zero on a feasible face. Treat negligible movement in
                // the step metric as zero before taking its logarithm.
                if !problem.cones().is_empty()
                    && kkt.primal <= RESIDUAL_NOISE
                    && dual_drift <= f64::EPSILON.sqrt() * self.weight.value * primal_drift
                {
                    dual_drift = 0.;
                }
                self.weight
                    .update(primal_drift, dual_drift, &kkt, self.exact_diagonal);

                // A weight inherited from another objective can collapse
                // when the active assignment changes. Cold starts need
                // freedom to find their own scale on sparse optimal faces.
                if (unit && warm) || (!problem.cones().is_empty() && problem.quadratic().is_none())
                {
                    self.weight.protect_feasibility(&kkt);
                }
                self.restarted = true;
                restarts += 1;
                epoch_iterations = 0;

                // The doubling interval limits rebuilds. Only timed solves
                // also wait to amortize setup. Otherwise scheduler delays
                // during setup can change the entire sequence of boosts.
                if !problem.cones().is_empty()
                    && error > SUFFICIENT_DECAY * at_start
                    && kkt.worst() > settings.tolerance
                    && iterations >= rebalanced.saturating_mul(2)
                    && (settings.time_limit.is_none() || since_rebalance.elapsed() >= self.setup)
                    && let Some(boosts) = self.rebalance(problem, &candidate, &workspace.products)
                {
                    rebalanced = iterations;
                    since_rebalance = Instant::now();
                    refinement = None;

                    if self.rebuild(problem, settings, boosts).await.is_err() {
                        break Status::DeviceError;
                    }
                }
            } else {
                epoch_error = Some((at_start, error));
            }
        };

        // The first step of an epoch only measured movement. If a
        // deadline cut the next batch short, recover the last completed
        // point, including when it was just that first step. An
        // interrupted prefix supplies no restart measurement.
        if poll_cone_steps
            && status == Status::TimeLimit
            && (unmeasured != 0 || epoch_iterations == 1)
        {
            iterations += u64::from(unmeasured);
            refinement
                .as_ref()
                .unwrap_or(&self.engine)
                .read_candidate(&mut candidate.x, &mut candidate.y);
            kkt = self.evaluate_candidate(problem, center, &mut candidate, &mut workspace.products);

            if !kkt.worst().is_finite() {
                status = Status::NumericalError;
            }
        }

        let status = if matches!(status, Status::IterationLimit | Status::TimeLimit)
            && let Some(saved) = fallback
        {
            (candidate, kkt) = saved;
            Status::Optimal
        } else {
            status
        };

        let limited = matches!(status, Status::IterationLimit | Status::TimeLimit);

        if matches!(status, Status::NumericalError | Status::DeviceError) {
            center.clear();
            self.weight = PrimalWeight::INITIAL;
            self.restarted = false;
        } else {
            center.x.copy_from_slice(&candidate.x);

            // A split step may improve x while the prices oscillate.
            // Compare the restart prices at the same final x. Swapping
            // keeps the latest iterate in the session for the next solve.
            let check_prices = limited
                && self.split.is_some()
                && settings.precision == Precision::F64
                && center_dual < kkt.dual
                && !settings.cancelled();

            if check_prices
                && let priced =
                    kkt::evaluate(problem, &candidate.x, &center.y, &mut workspace.products)
                && priced.dual < kkt.dual
                && priced.global_dual <= kkt.global_dual
                && priced.gap <= kkt.gap
            {
                core::mem::swap(&mut center.y, &mut candidate.y);
                kkt = priced;
            } else {
                center.y.copy_from_slice(&candidate.y);
            }
        }

        if limited
            && let Some((saved, measured)) = best
            && measured.worst() < kkt.worst()
        {
            candidate = saved;
            kkt = measured;
        }

        self.workspace = workspace;

        let sign = problem.sense().sign();
        let Point { x, mut y } = candidate;

        for multiplier in &mut y {
            *multiplier *= sign;
        }

        Solution {
            status,
            certificate,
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
        problem: &Problem,
        center: &Point,
        candidate: &mut Point,
        products: &mut Products,
    ) -> Kkt {
        let Point { x, y } = candidate;

        self.restore_primal(problem, center, x);
        self.scaling.to_original(&mut [], y);
        LorentzBoost::rows(&self.boosts, y, false);

        for (y, center) in y.iter_mut().zip(&center.y) {
            *y += center;
        }

        kkt::evaluate(problem, x, y, products)
    }

    fn restore_primal(&self, problem: &Problem, center: &Point, x: &mut [f64]) {
        self.scaling.to_original(x, &mut []);
        LorentzBoost::columns(&self.boosts, x, false);

        let vars = problem.var_bounds();

        for (((x, center), &lower), &upper) in x
            .iter_mut()
            .zip(&center.x)
            .zip(vars.lower())
            .zip(vars.upper())
        {
            *x = (*x + center).clamp(lower, upper);
        }
    }

    /// Moves the center to `(x, y)`, given in original units with their
    /// products, and hands the engine the problem relative to it.
    fn recenter(
        &mut self,
        problem: &Problem,
        center: &mut Point,
        candidate: &mut Point,
        workspace: &mut Workspace,
        refinement: Option<&mut Box<dyn Engine>>,
    ) {
        let Workspace {
            displacement,
            cone_prices,
            products,
        } = workspace;

        // The new center owns the current point. Its old buffers and the
        // next displacement are free until the engine reads a fresh step.
        core::mem::swap(center, candidate);
        let Point { x, y } = center;
        let sign = problem.sense().sign();
        let (rows, vars) = (problem.row_bounds(), problem.var_bounds());

        fn shift<'a>(bounds: &'a [f64], by: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
            bounds.iter().zip(by).map(|(bound, by)| bound - by)
        }

        let (lower, upper) = (candidate, displacement);

        for (out, side) in [(&mut lower.y, rows.lower()), (&mut upper.y, rows.upper())] {
            out.clear();
            out.extend(self.scaling.scaled_rows(shift(side, &products.activity)));
        }

        for (out, side) in [(&mut lower.x, vars.lower()), (&mut upper.x, vars.upper())] {
            out.clear();
            out.extend(self.scaling.scaled_vars(shift(side, x)));
        }

        // A new KKT check will replace both products. Keep Aᵀy
        // available for the extra assignment check after the first step.
        let objective = &mut products.qx;
        objective.resize(x.len(), 0.0);

        for (j, value) in objective.iter_mut().enumerate() {
            *value = if vars.lower()[j] == vars.upper()[j] {
                0.
            } else {
                sign * problem.objective()[j] + *value - products.aty[j]
            };
        }

        // Only a cone projection needs Ax and the dual center together.
        let (dual_center, cone_shift) = if problem.cones().is_empty() {
            (products.activity.as_mut_slice(), &mut [][..])
        } else {
            for block in problem.cones() {
                for (value, b) in products.activity[block.rows()]
                    .iter_mut()
                    .zip(block.offset())
                {
                    *value += b;
                }
            }

            LorentzBoost::rows(&self.boosts, &mut products.activity, false);
            cone_prices.resize(y.len(), 0.);
            (cone_prices.as_mut_slice(), products.activity.as_mut_slice())
        };
        dual_center.copy_from_slice(y);

        LorentzBoost::columns(&self.boosts, objective, true);
        LorentzBoost::rows(&self.boosts, dual_center, true);
        self.scaling
            .scale_center(objective, dual_center, cone_shift);

        refinement.unwrap_or(&mut self.engine).recenter(&Centered {
            objective,
            row_lower: &lower.y,
            row_upper: &upper.y,
            var_lower: &lower.x,
            var_upper: &upper.x,
            dual_center,
            cone_shift,
        });

        // A deadline or device failure can precede the next engine read.
        lower.x.copy_from_slice(x);
        lower.y.copy_from_slice(y);
    }

    /// Boosts that balance every cone at `candidate`, or `None` when none
    /// moved by at least `REBALANCE` in rapidity from the current ones.
    fn rebalance(
        &self,
        problem: &Problem,
        candidate: &Point,
        products: &Products,
    ) -> Option<Vec<LorentzBoost>> {
        let mut moved = false;
        let mut boosts = Vec::new();

        let mut mixed = vec![false; problem.num_vars()];
        // Both lists follow the cones in row order.
        let mut current = self.boosts.iter().peekable();
        let readers = problem.constraints().transpose();

        for cone in problem.cones() {
            let current = current.next_if(|b| b.head() == cone.rows().start);
            let estimate =
                LorentzBoost::balancing(problem, &readers, cone, &products.activity, &candidate.y);

            match estimate {
                Some(estimate) => {
                    moved |= LorentzBoost::distance(current, Some(&estimate)) >= REBALANCE;

                    if estimate.rapidity().abs() >= REBALANCE / 2.0 && estimate.claim(&mut mixed) {
                        boosts.push(estimate);
                    }
                }
                None => boosts.extend(current.filter(|b| b.claim(&mut mixed))),
            }
        }

        moved.then_some(boosts)
    }

    fn steps(&self) -> Steps {
        let primal = self.step / self.weight.value;
        let dual = self.step * self.weight.value;
        // τσ‖A‖² ≤ 0.8² and τ‖Q‖ ≤ 0.5 imply
        // 1/τ − σ‖A‖² > ‖Q‖/2, including after a weight update.
        let primal = if self.quadratic_norm > 0.0 {
            primal.min(0.5 / self.quadratic_norm)
        } else {
            primal
        };

        // τ = η/ω, σ = ηω/δ and β = ηδω keep η²‖δQ + δ⁻¹AᵀA‖ ≤ 0.99².
        let (dual, auxiliary) = match &self.split {
            Some(split) => (
                dual / split.delta(),
                self.step * split.delta() * self.weight.value,
            ),
            None => (dual, 0.0),
        };
        Steps {
            primal,
            dual,
            auxiliary,
        }
    }

    /// The norm of `T(z) − z` in the PDHG metric, scaled by `η`.
    fn fixed_point_error(&self, steps: Steps, movement: Movement) -> f64 {
        let primal = if self.quadratic_norm > 0.0 {
            self.step / steps.primal
        } else {
            self.weight.value
        };

        let mut squared = primal * movement.primal_sq
            + movement.dual_sq / self.weight.value
            + 2.0 * self.step * movement.cross;

        if let Some(split) = &self.split {
            // η‖T(z) − z‖²_P with σ = ηω/δ and β = ηδω, as in cuPDQPx §3.3.
            let delta = split.delta();
            squared += (delta - 1.0) * movement.dual_sq / self.weight.value
                + movement.auxiliary_sq / (delta * self.weight.value)
                - 2.0 * self.step * movement.auxiliary_cross;
        }

        if squared.is_finite() {
            squared.max(0.0).sqrt()
        } else {
            f64::NAN
        }
    }
}

/// The diagonal of a scaled Hessian with no off-diagonal entries and no
/// negative diagonal entry, or `None`.
fn diagonal_curvature(q: &crate::sparse::Csr<f64>) -> Option<Vec<f64>> {
    (0..q.nrows())
        .map(|row| {
            let (cols, values) = q.row(row);
            cols.iter()
                .zip(values)
                .try_fold(0.0, |sum, (&col, &value)| {
                    (col as usize == row).then_some(sum + value)
                })
                .filter(|q| *q >= 0.0)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::engine::{DeviceFailure, Pending};
    use super::*;
    use crate::sparse::Csr;

    #[test]
    fn timed_cone_steps_return_the_interrupted_prefix_in_original_units() {
        // Cancel before the second step, inside the batch, and just
        // before its measured end. Compare with an independent solve
        // capped at exactly that many completed primal and dual steps.
        struct CancelAt {
            inner: Box<dyn Engine>,
            control: Control,
            stop_after: u32,
            polls: core::cell::Cell<u32>,
        }

        impl Engine for CancelAt {
            fn recenter(&mut self, data: &Centered<'_>) {
                self.inner.recenter(data);
            }

            fn advance(
                &mut self,
                steps: Steps,
                iterations: u32,
            ) -> Pending<'_, Result<Movement, DeviceFailure>> {
                self.inner.advance(steps, iterations)
            }

            fn advance_until(
                &mut self,
                steps: Steps,
                iterations: u32,
                expired: &dyn Fn() -> bool,
            ) -> Option<engine::TimedBatch> {
                self.inner.advance_until(steps, iterations, &|| {
                    if self.polls.get() == self.stop_after {
                        self.control.cancel();
                    }

                    self.polls.set(self.polls.get() + 1);
                    expired()
                })
            }

            fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
                self.inner.read_candidate(x, y);
            }
        }

        let p = Problem::maximize(
            vec![1., -0.5],
            Csr::from_triplets(3, 2, [(1, 0, 3.), (2, 1, 5.)]).unwrap(),
            crate::Bounds::free(3),
            crate::Bounds::free(2),
        )
        .unwrap()
        .with_cones(vec![
            crate::SecondOrderCone::new(0, vec![2., 0., 0.]).unwrap(),
        ])
        .unwrap();

        let solve = |iteration_limit, control| {
            let settings = Settings {
                iteration_limit,
                control,
                tolerance: 1e-12,
                ..Settings::default()
            };
            let mut solver = Solver::new(&p, settings).unwrap();
            solver.warm_start(&[0.05, 0.1], &[0.; 3]).unwrap();
            solver
        };

        for stop_after in [1, 4, 8] {
            let control = Control::new();
            let mut timed = solve(64, Some(control.clone()));
            let Backend::Pdhg(pdhg) = &mut timed.backend else {
                unreachable!();
            };
            let inner = core::mem::replace(&mut pdhg.engine, Box::new(Unplugged));
            pdhg.engine = Box::new(CancelAt {
                inner,
                control: control.clone(),
                stop_after,
                polls: core::cell::Cell::new(0),
            });

            let interrupted = timed.solve();
            let ordinary = solve(u64::from(stop_after), None).solve();
            assert_eq!(interrupted.status, Status::Interrupted);
            assert_eq!(ordinary.status, Status::IterationLimit);
            assert_eq!(interrupted.iterations, u64::from(stop_after));
            assert_eq!(control.progress().iterations, interrupted.iterations);
            assert_eq!(interrupted.x, ordinary.x);
            assert_eq!(interrupted.y, ordinary.y);
            assert_eq!(interrupted.objective, ordinary.objective);
            assert_eq!(interrupted.residuals.primal, ordinary.residuals.primal);
            assert_eq!(interrupted.residuals.dual, ordinary.residuals.dual);
            assert_eq!(interrupted.residuals.gap, ordinary.residuals.gap);
        }
    }

    #[test]
    fn timed_cone_batches_keep_the_original_measurements_and_restarts() {
        let p = Problem::minimize(
            vec![-1., -0.5],
            Csr::from_triplets(3, 2, [(1, 0, 1.), (2, 1, 2.)]).unwrap(),
            crate::Bounds::free(3),
            crate::Bounds::free(2),
        )
        .unwrap()
        .with_cones(vec![
            crate::SecondOrderCone::new(0, vec![1., 0., 0.]).unwrap(),
        ])
        .unwrap();

        for limit in [1, 3, 12, 31] {
            let solve = |time_limit| {
                let settings = Settings {
                    time_limit,
                    iteration_limit: limit,
                    tolerance: 1e-12,
                    ..Settings::default()
                };

                Solver::new(&p, settings).unwrap().solve()
            };
            let ordinary = solve(None);
            let timed = solve(Some(Duration::from_secs(60)));
            assert_eq!(timed.status, ordinary.status);
            assert_eq!(timed.iterations, ordinary.iterations);
            assert_eq!(timed.restarts, ordinary.restarts);
            assert_eq!(timed.x, ordinary.x);
            assert_eq!(timed.y, ordinary.y);
            assert_eq!(timed.residuals.gap, ordinary.residuals.gap);
        }
    }

    #[test]
    fn cancelled_cone_setup_does_not_install_a_partial_engine() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(2, 1, [(1, 0, 1.)]).unwrap(),
            crate::Bounds::free(2),
            crate::Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![crate::SecondOrderCone::new(0, vec![1., 0.]).unwrap()])
        .unwrap();

        let control = Control::new();
        let settings = Settings {
            control: Some(control.clone()),
            tolerance: 1e-8,
            iteration_limit: 1_000,
            ..Settings::default()
        };

        let load = || {
            block_on(Pdhg::new_until(
                &p,
                &settings,
                Vec::new(),
                Setup::Fallback(Instant::now()),
            ))
            .unwrap()
        };

        let mut solver = Solver::new_socp(&p, settings.clone()).unwrap();
        solver.warm_start(&[0.25], &[0., 0.]).unwrap();

        control.cancel();
        assert!(load().is_none());
        let interrupted = solver.solve();
        assert_eq!(interrupted.status, Status::Interrupted);
        assert_eq!(interrupted.x, [0.25]);
        assert_eq!(interrupted.iterations, 0);

        control.reset();
        assert!(load().is_some());
        let resumed = solver.solve();
        assert_eq!(resumed.status, Status::Optimal);
        assert!((resumed.objective + 1.).abs() < 1e-6);
    }

    #[cfg(feature = "wgpu")]
    #[test]
    fn changing_unit_sum_costs_relearns_the_gpu_weight_only_after_a_large_rotation() {
        let p = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        let settings = Settings {
            device: Device::Wgpu,
            precision: Precision::F32,
            tolerance: 1e-4,
            ..Settings::default()
        };
        let mut solver = Solver::new(&p, settings).unwrap();
        let first = solver.solve();
        assert_eq!(first.status, Status::Optimal);

        let Backend::Pdhg(pdhg) = &mut solver.backend else {
            unreachable!();
        };
        assert!(pdhg.restarted);
        pdhg.weight.value = 0.125;
        let weight = |solver: &Solver| match &solver.backend {
            Backend::Pdhg(pdhg) => pdhg.weight.value,
            _ => unreachable!(),
        };

        assert!(solver.set_objective(vec![0., f64::NAN]).is_err());
        assert_eq!(weight(&solver), 0.125);
        solver.set_objective(vec![2., 0.1]).unwrap();
        assert_eq!(weight(&solver), 0.125);
        solver.set_objective(vec![0., 1.]).unwrap();
        assert_eq!(weight(&solver), 1.);
        assert_eq!(solver.center.x, first.x);
        assert_eq!(solver.center.y, first.y);

        let second = solver.solve();
        assert_eq!(second.status, Status::Optimal);
        assert!((second.x[0] - 1.).abs() <= 1e-4);
        assert!(second.x[1].abs() <= 1e-4);
    }

    #[test]
    fn cone_weight_floor_requires_observed_balance_and_primal_dominance() {
        let mut residuals = kkt::evaluate(&problem(), &[0.; 2], &[0.; 2], &mut Products::default());
        residuals.primal = 1e-4;
        residuals.dual = 1e-8;
        let mut weight = PrimalWeight::INITIAL;
        weight.value = 1e-3;
        weight.protect_feasibility(&residuals);
        assert_eq!(weight.value, 1e-3);

        residuals.dual = residuals.primal;
        weight.update(1., 1., &residuals, false);
        let balanced = weight.value;
        weight.value = balanced / 100.;
        weight.protect_feasibility(&residuals);
        assert_eq!(weight.value, balanced / 100.);
        residuals.dual = 1e-10;
        weight.protect_feasibility(&residuals);
        assert_eq!(weight.value, balanced / 4.);
    }

    #[test]
    fn exact_diagonal_uses_drift_even_when_stationarity_is_nearly_exact() {
        let p = problem();
        let mut residuals = kkt::evaluate(&p, &[0.; 2], &[0.; 2], &mut Products::default());
        residuals.primal = 1e-4;
        residuals.dual = 1e-13;
        let mut weight = PrimalWeight::INITIAL;
        weight.update(1., 10., &residuals, false);
        assert_eq!(weight.value, 1.);
        weight.update(1., 10., &residuals, true);
        assert!(weight.value > 1.);
        weight.update(0., 10., &residuals, true);
        assert_eq!(weight.value, weight.best.0);
    }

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
    fn untimed_cone_balancing_survives_slow_setup() {
        // t - s = 0.002 and t² >= s² + 1 imply t + s >= 500.
        let p = Problem::minimize(
            vec![1., 1.],
            Csr::from_triplets(4, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 1.), (2, 1, 1.)]).unwrap(),
            Bounds::new(
                vec![
                    0.002,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0.002, f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::free(2),
        )
        .unwrap()
        .with_cones(vec![
            crate::SecondOrderCone::new(1, vec![0., 0., 1.]).unwrap(),
        ])
        .unwrap();

        let mut solver = Solver::new(
            &p,
            Settings {
                iteration_limit: 20_000,
                tolerance: 1e-8,
                ..Settings::default()
            },
        )
        .unwrap();
        let Backend::Pdhg(pdhg) = &mut solver.backend else {
            unreachable!("constructed with PDHG");
        };
        pdhg.setup = Duration::MAX;
        let answer = solver.solve();
        assert_eq!(answer.status, Status::Optimal, "{answer:?}");
        assert!((answer.objective - 500.).abs() < 1e-5);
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
        assert!(solver.center.x.iter().any(|&x| x != 0.0));

        let engine = match &mut solver.backend {
            Backend::Pdhg(pdhg) => &mut pdhg.engine,
            _ => unreachable!("constructed with PDHG"),
        };

        let working = core::mem::replace(engine, Box::new(Unplugged));
        let last = solver.center.clone();
        let failed = solver.solve();
        assert_eq!(failed.status, Status::DeviceError);
        // The shifted bounds must never escape as a solution.
        assert_eq!(failed.x, last.x);
        assert_eq!(failed.y, last.y);
        assert!(solver.center.x.iter().all(|&x| x == 0.0));
        assert!(solver.center.y.iter().all(|&y| y == 0.0));

        // With the device back, the session solves as a new one does.
        match &mut solver.backend {
            Backend::Pdhg(pdhg) => pdhg.engine = working,
            _ => unreachable!("constructed with PDHG"),
        }

        solver.settings = Settings::default();
        let resumed = solver.solve();
        let fresh = Solver::new(&problem(), Settings::default())
            .expect("valid settings")
            .solve();
        assert_eq!(resumed.status, Status::Optimal);
        assert_eq!(resumed.iterations, fresh.iterations);
        assert_eq!(resumed.objective.to_bits(), fresh.objective.to_bits());
    }

    /// A diagonal Q, here with a zero diagonal entry, takes the exact
    /// proximal step without the curvature cap; any other Q without cones
    /// takes the split step. Both reach the known optimum.
    #[test]
    fn quadratics_without_cones_route_to_the_exact_or_the_split_step() {
        let cases = [
            // x² − x − 2y: optimal at (1/6, 35/18) on x + 3y = 6.
            (
                vec![(0, 0, 2.0)],
                false,
                [1.0 / 6.0, 35.0 / 18.0],
                -4.0 - 1.0 / 36.0,
            ),
            // x² + xy + y² − x − 2y: the unconstrained minimizer (0, 1).
            (
                vec![(0, 0, 2.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 2.0)],
                true,
                [0.0, 1.0],
                -1.0,
            ),
        ];

        for (entries, split, x, objective) in cases {
            let hessian = Csr::from_triplets(2, 2, entries).expect("a valid matrix");
            let qp = problem()
                .with_quadratic(hessian)
                .expect("a convex quadratic");
            let mut solver = Solver::new(&qp, Settings::default()).expect("valid settings");

            match &solver.backend {
                Backend::Pdhg(pdhg) => {
                    assert_eq!(pdhg.split.is_some(), split);
                    assert_eq!(pdhg.quadratic_norm, 0.0, "no curvature cap");
                }
                _ => unreachable!("constructed with PDHG"),
            }
            let solution = solver.solve();
            assert_eq!(solution.status, Status::Optimal);
            assert!(
                (solution.objective - objective).abs() < 1e-3,
                "{}",
                solution.objective
            );

            for (found, expected) in solution.x.iter().zip(x) {
                assert!((found - expected).abs() < 1e-2, "{found} vs {expected}");
            }
        }
    }

    fn split_qp() -> Problem {
        let q = Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)])
            .expect("symmetric positive definite");
        problem().with_quadratic(q).unwrap()
    }

    #[test]
    fn split_restarts_recompute_costs_and_prices_when_a_bound_changes_activity() {
        let p = split_qp();
        let settings = Settings {
            tolerance: 1e-9,
            ..Settings::default()
        };
        let mut solver = Solver::new(&p, settings).unwrap();

        // At x = 1.5 the second constraint x + 3y <= 6 is tight
        // only for the first objective. Reuse the same workspace.
        let tight = ([-6.5, -10.5], 1.5, -2.);
        let slack = ([-3.5, -2.5], 0.5, 0.);

        for (cost, y, price) in [tight, slack, tight] {
            solver.set_objective(cost.to_vec()).unwrap();
            let solution = solver.solve();
            assert_eq!(solution.status, Status::Optimal);
            assert!((solution.x[0] - 1.5).abs() <= 1e-7);
            assert!((solution.x[1] - y).abs() <= 1e-7);
            assert!(solution.y[0].abs() <= 1e-7);
            assert!((solution.y[1] - price).abs() <= 1e-7);
        }
    }

    #[test]
    fn split_limits_check_earlier_prices_at_the_last_primal_point() {
        let mut p = split_qp();
        p.set_objective(vec![-1., -5.]).unwrap();
        let settings = Settings {
            iteration_limit: 13,
            check_every: 1,
            tolerance: 1e-12,
            ..Settings::default()
        };
        let mut solver = Solver::new(&p, settings).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::IterationLimit);
        assert_eq!(result.iterations, 13);
        assert_eq!(result.x, solver.center.x);

        let mut products = Products::default();
        let last = kkt::evaluate(&p, &result.x, &solver.center.y, &mut products);
        let priced = kkt::evaluate(&p, &result.x, &result.y, &mut products);
        assert_eq!(result.objective, last.primal_objective);
        assert_eq!(result.residuals.primal, last.primal);
        assert_eq!(result.dual_objective, priced.dual_objective);
        assert_eq!(result.residuals.dual, priced.dual);
        assert_eq!(result.residuals.gap, priced.gap);
        assert!(priced.dual < last.dual);
        assert!(priced.global_dual <= last.global_dual);
        assert!(priced.gap < last.gap);
    }

    #[test]
    fn only_a_nonnegative_diagonal_counts_as_diagonal_curvature() {
        let matrix = |entries: Vec<(usize, usize, f64)>| Csr::from_triplets(3, 3, entries).unwrap();
        assert_eq!(
            diagonal_curvature(&matrix(vec![(0, 0, 2.0), (2, 2, 0.5)])),
            Some(vec![2.0, 0.0, 0.5])
        );
        assert_eq!(
            diagonal_curvature(&matrix(vec![(0, 0, 1.0), (0, 1, 1e-9), (1, 0, 1e-9)])),
            None
        );
        assert_eq!(diagonal_curvature(&matrix(vec![(1, 1, -1.0)])), None);
    }
}
