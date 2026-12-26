//! Linear, convex quadratic, and second-order cone optimization.
//! For integer columns, see [`solve_milp`] and [`solve_misocp`].
//!
//! A [`Problem`] is a linear objective with two-sided bounds on rows and
//! variables. A [`Solver`] is a session on one problem: it solves, keeps the
//! point it reached, and warm starts the next solve after the data changes.
//! [`QuadraticLayer`] solves a batch of diagonal quadratic programs with
//! shared constraints and differentiates their minimizers.
//! The iteration runs on the [`Device`] and in the [`Precision`] chosen in
//! [`Settings`]; residuals are always measured in `f64` on the original problem.
//!
//! For smooth nonlinear problems with row and variable bounds, see [`solve_nlp`] and [`Nlp`].
//! Use [`trajectory`] for joint discrete models and [`flight`] for planar tracking.
//!
//! # Features
//!
//! The default build iterates on one CPU thread and has no dependencies.
//!
//! - `hooks`: observe original-unit PDHG candidates with a solve-local callback.
//! - `python`: build the native extension for the PyTorch quadratic layer.
//! - `threads`: let [`Settings::threads`] spread the iteration over a pool.
//! - `wgpu`: enable [`Device::Wgpu`], a GPU through Metal, Vulkan, DirectX 12
//!   or WebGPU. In a browser, use [`Solver::new_async`] and
//!   [`Solver::solve_async`], since a thread cannot block there.
//! - `cuda`: enable [`Device::Cuda`] and [`Device::CudaGrid`].
//! - `direct`: enable [`Solver::new_direct`] for bounded LPs and QPs, plus
//!   active-set refinement and additional LP certificate recovery in PDHG.
//!   Also enables `Sensitivity`, the derivatives of LP and QP solutions.
//!
//! # Examples
//!
//! ```
//! use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
//!
//! // minimize −x − 2y  subject to  x + y ≤ 4,  x + 3y ≤ 6,  x, y ≥ 0
//! let constraints =
//!     Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)])?;
//! let problem = Problem::minimize(
//!     vec![-1.0, -2.0],
//!     constraints,
//!     Bounds::new(vec![f64::NEG_INFINITY; 2], vec![4.0, 6.0])?,
//!     Bounds::new(vec![0.0; 2], vec![f64::INFINITY; 2])?,
//! )?;
//!
//! let mut solver = Solver::new(&problem, Settings::default())?;
//! let solution = solver.solve();
//! assert_eq!(solution.status, Status::Optimal);
//! assert!((solution.objective + 5.0).abs() < 1e-3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod banded;
pub mod flight;
pub mod game;
mod mps;
mod nlp;
mod pdlp;
mod problem;
#[cfg(feature = "python")]
mod python;
mod scalar;
mod sparse;
pub mod trajectory;

pub use mps::{MpsError, MpsErrorKind, MpsModel, parse_mps, parse_qps};
pub use nlp::{
    Nlp, SqpError, SqpGlobalization, SqpSettings, SqpSolution, SqpStatus, solve_nlp,
    solve_nlp_with_globalization,
};
pub use pdlp::milp::{
    BatchError, Incumbent, Indicator, MilpError, MilpMethod, MilpSolution, MilpStatus,
    MilpWarmState, relaxation_batch, solve_milp, solve_milp_with_hint, solve_milp_with_indicators,
    solve_milp_with_indicators_and_hint,
};
pub use pdlp::misocp::{MisocpMethod, MisocpSolution, solve_misocp};
pub use pdlp::{
    BasisStatus, Certificate, Control, Device, LayerError, LayerGradients, LayerOutput, Progress,
    QuadraticLayer, Residuals, Settings, SettingsError, SocpCertificate, Solution, Solver, Status,
};
#[cfg(feature = "direct")]
pub use pdlp::{ProblemTangent, Sensitivity, SensitivityError, SolutionTangent};
pub use problem::{Bounds, Problem, ProblemError, SecondOrderCone, Sense};
pub use scalar::{Precision, Real};
pub use sparse::{Csr, SparseError};
