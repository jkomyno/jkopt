//! A multi-backend first-order solver for linear programs.

mod problem;
mod scalar;
mod sparse;

pub use problem::{Bounds, Problem, ProblemError, Sense};
pub use scalar::{Precision, Real};
pub use sparse::{Csr, SparseError};
