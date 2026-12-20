//! Allocation-free static optimization kernels for embedded jkopt targets.
//!
//! The crate is `no_std` outside tests, forbids unsafe code, and stores every
//! plan, point, workspace, and session state in fixed-size arrays. It supports
//! small linear, quadratic, and second-order cone programs with box rows and
//! Lorentz cone blocks.

#![cfg_attr(not(test), no_std)]
#![forbid(unsafe_code)]

mod kernel;
mod plan;
mod scalar;
mod session;

pub use kernel::{Kernel, KernelError, Mcu, Measures, Progress};
pub use plan::{Cone, Inputs, Interval, Matrix, Plan, PlanError, Point, State, Workspace};
pub use scalar::{ArithmeticError, Scalar};
pub use session::{Report, Selection, StaticSolver, Stop};
