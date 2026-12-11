//! A multi-backend first-order solver for linear programs.

mod mps;
mod pdlp;
mod problem;
mod scalar;
mod sparse;

pub use mps::{MpsError, MpsErrorKind, MpsModel, parse_mps};
pub use pdlp::{Residuals, Settings, SettingsError, Solution, Solver, Status};
pub use problem::{Bounds, Problem, ProblemError, Sense};
pub use scalar::{Precision, Real};
pub use sparse::{Csr, SparseError};
