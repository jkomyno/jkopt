//! Persistent session control around a reusable embedded kernel.

use crate::kernel::{Kernel, KernelError, Measures, Progress};
use crate::plan::{Inputs, Interval, Point, State};
use crate::scalar::{ArithmeticError, Scalar};

/// Why a solve stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stop {
    /// A candidate met the tolerance and was accepted.
    Converged,
    /// The kernel finished its iteration cap before meeting the tolerance.
    IterationLimit,
    /// The tick budget ran out before a point could be certified.
    Deadline,
    /// The inputs were non-finite, unordered, or otherwise invalid.
    InvalidInput,
    /// Checked arithmetic failed during the solve or residual evaluation.
    NumericalError,
    /// The kernel reported a device failure.
    DeviceError,
    /// The acceptance callback rejected an otherwise converged candidate.
    Rejected,
}

/// Which point a report refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Selection {
    /// This solve published a new certified point.
    Fresh,
    /// The previously certified point remains selected.
    Previous,
    /// No certified point exists.
    Unavailable,
}

/// The result of one session solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Report<S> {
    /// Why the solve stopped.
    pub stop: Stop,
    /// Whether a fresh or previous point is selected.
    pub selection: Selection,
    /// Iterations completed by the kernel, or zero on an immediate failure.
    pub iterations: u32,
    /// Residual measures when the kernel returned a candidate to evaluate.
    pub residuals: Option<Measures<S>>,
}

/// A session that owns a kernel and persistent warm and certified state.
pub struct StaticSolver<'state, K, S, const N: usize, const M: usize>
where
    S: Scalar,
    K: Kernel<N, M, Word = S>,
{
    kernel: K,
    state: &'state mut State<S, N, M>,
    tolerance: S,
}

impl<'state, K, S, const N: usize, const M: usize> StaticSolver<'state, K, S, N, M>
where
    S: Scalar,
    K: Kernel<N, M, Word = S>,
{
    /// Creates a solver and validates that the tolerance is positive and
    /// finite.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::InvalidValue`] for a non-finite, zero, or
    /// negative tolerance.
    pub fn new(
        kernel: K,
        state: &'state mut State<S, N, M>,
        tolerance: S,
    ) -> Result<Self, ArithmeticError> {
        let tolerance = tolerance.validate()?;

        if tolerance > S::ZERO {
            Ok(Self {
                kernel,
                state,
                tolerance,
            })
        } else {
            Err(ArithmeticError::InvalidValue)
        }
    }

    /// Returns the last certified point, if any.
    pub fn certified(&self) -> Option<&Point<S, N, M>> {
        self.state.certified()
    }

    /// Runs the kernel and publishes a converged candidate when accepted.
    ///
    /// [`crate::Mcu`] checks the normalized primal, dual and gap measures
    /// before the first step and after each step through the iteration cap.
    /// A warm point can therefore converge with zero iterations. The deadline
    /// is polled before and after acceptance, so the callback should be bounded.
    ///
    /// The closure receives a candidate and the inputs, returning whether the
    /// candidate may be published. On every non-fresh result the previously
    /// certified point, if any, remains unchanged.
    pub fn solve<C: FnMut() -> u32, F: FnOnce(&Point<S, N, M>, &Inputs<'_, S, N, M>) -> bool>(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        remaining_ticks: &mut C,
        accept: F,
    ) -> Report<S> {
        if !inputs_valid(inputs) {
            return failure(self.state, Stop::InvalidInput, 0, None);
        }

        if remaining_ticks() == 0 {
            return failure(self.state, Stop::Deadline, 0, None);
        }

        let tolerance = self.tolerance;
        let state = &mut *self.state;
        let mut progress = Progress { iterations: 0 };
        let measures = match self.kernel.run_until(
            inputs,
            &state.warm,
            &mut state.candidate,
            tolerance,
            remaining_ticks,
            &mut progress,
        ) {
            Ok(measures) => measures,
            Err(error) => {
                return failure(state, map_error(error), progress.iterations, None);
            }
        };

        if remaining_ticks() == 0 {
            return failure(state, Stop::Deadline, progress.iterations, Some(measures));
        }

        if !measures.within(tolerance) {
            return failure(
                state,
                Stop::IterationLimit,
                progress.iterations,
                Some(measures),
            );
        }

        let accepted = accept(&state.candidate, inputs);

        if remaining_ticks() == 0 {
            return failure(state, Stop::Deadline, progress.iterations, Some(measures));
        }

        if !accepted {
            return failure(state, Stop::Rejected, progress.iterations, Some(measures));
        }

        copy_point_into(&mut state.certified, &state.candidate);
        state.certified_valid = true;
        copy_point_into(&mut state.warm, &state.candidate);

        Report {
            stop: Stop::Converged,
            selection: Selection::Fresh,
            iterations: progress.iterations,
            residuals: Some(measures),
        }
    }
}

fn map_error(error: KernelError) -> Stop {
    match error {
        KernelError::Arithmetic(_) => Stop::NumericalError,
        KernelError::Deadline => Stop::Deadline,
        KernelError::Device => Stop::DeviceError,
    }
}

fn failure<S: Scalar, const N: usize, const M: usize>(
    state: &State<S, N, M>,
    stop: Stop,
    iterations: u32,
    residuals: Option<Measures<S>>,
) -> Report<S> {
    let selection = if state.certified_valid {
        Selection::Previous
    } else {
        Selection::Unavailable
    };

    Report {
        stop,
        selection,
        iterations,
        residuals,
    }
}

fn copy_point_into<S: Scalar, const N: usize, const M: usize>(
    target: &mut Point<S, N, M>,
    source: &Point<S, N, M>,
) {
    target.x = source.x;
    target.y = source.y;
}

fn inputs_valid<S: Scalar, const N: usize, const M: usize>(inputs: &Inputs<'_, S, N, M>) -> bool {
    if inputs
        .objective
        .iter()
        .any(|value| value.validate().is_err())
    {
        return false;
    }

    if inputs
        .cone_offset
        .iter()
        .any(|value| value.validate().is_err())
    {
        return false;
    }

    if inputs
        .variables
        .iter()
        .any(|interval| !interval_valid(interval))
    {
        return false;
    }

    if inputs.rows.iter().any(|interval| !interval_valid(interval)) {
        return false;
    }

    true
}

fn interval_valid<S: Scalar>(interval: &Interval<S>) -> bool {
    let lower = match interval.lower {
        Some(value) => match value.validate() {
            Ok(value) => Some(value),
            Err(_) => return false,
        },
        None => None,
    };
    let upper = match interval.upper {
        Some(value) => match value.validate() {
            Ok(value) => Some(value),
            Err(_) => return false,
        },
        None => None,
    };

    match (lower, upper) {
        (Some(lower), Some(upper)) => lower <= upper,
        _ => true,
    }
}
