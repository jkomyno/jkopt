//! A multi-backend first-order solver for linear programs.

mod scalar;
mod sparse;

pub use scalar::{Precision, Real};
pub use sparse::{Csr, SparseError};
