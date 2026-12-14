//! C interface to the jkopt solver.
//!
//! Each function validates its pointers, runs the safe Rust API and turns the
//! result into a code. A panic never crosses into C: it becomes
//! [`JkoptCode::Panic`], and a handle that was being changed stays unusable.

use std::any::Any;
use std::cell::RefCell;
use std::ffi::{CString, c_char};
use std::mem::MaybeUninit;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::Duration;

use jkopt::{
    Bounds, Control, Csr, MilpError, MilpSolution, MilpStatus, Problem, ProblemTangent,
    SecondOrderCone, Sensitivity, SensitivityError, Settings, SettingsError, Solution,
    SolutionTangent, Solver, Status, solve_milp,
};

/// The outcome of a call. New codes can be added at the end.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JkoptCode {
    /// The call succeeded. A solve that stopped early also returns this code
    /// and reports why in its status.
    Ok = 0,
    /// A required pointer is null.
    NullPointer = 1,
    /// A value or dimension is invalid.
    InvalidArgument = 2,
    /// This method or build cannot handle the request.
    Unsupported = 3,
    /// The solution has no derivative, or is too inaccurate to tell.
    NotDifferentiable = 4,
    /// A factorization or derivative failed numerically.
    Numerical = 5,
    /// An internal error. Free the handles involved in the call.
    Panic = 6,
}

/// Direction of the objective.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JkoptSense {
    /// Minimize the objective.
    Minimize = 0,
    /// Maximize the objective.
    Maximize = 1,
}

/// Algorithm for continuous problems.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JkoptMethod {
    /// Choose from the structure of the problem.
    Auto = 0,
    /// First-order method for linear, quadratic and conic problems.
    Pdhg = 1,
    /// Revised simplex for linear problems.
    Simplex = 2,
    /// Sparse factorization for linear and quadratic problems.
    Direct = 3,
}

/// Why a solve stopped. New values can be added at the end.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JkoptStatus {
    /// Solved to the tolerance.
    Optimal = 0,
    /// No point satisfies the constraints.
    Infeasible = 1,
    /// The objective, or the relaxation of a mixed-integer problem, is
    /// unbounded.
    Unbounded = 2,
    /// The iteration limit was reached.
    IterationLimit = 3,
    /// The time limit was reached.
    TimeLimit = 4,
    /// The node limit of a mixed-integer search was reached.
    NodeLimit = 5,
    /// The solve was cancelled through its control.
    Interrupted = 6,
    /// The solver could not verify a result.
    NumericalError = 7,
    /// Any other failure.
    OtherError = 8,
}

/// Solver options. Start from jkopt_settings_default().
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct JkoptSettings {
    /// A JkoptMethod. Ignored by jkopt_solve_milp().
    pub method: u32,
    /// CPU threads.
    pub threads: u32,
    /// Relative optimality tolerance, or relative gap of a mixed-integer
    /// search.
    pub tolerance: f64,
    /// Wall-clock limit in seconds. Infinity means no limit.
    pub time_limit: f64,
    /// Largest number of iterations.
    pub iteration_limit: u64,
    /// Largest number of LP solves of a mixed-integer search.
    pub node_limit: u64,
}

/// Summary of a solution. Unknown numbers are NaN.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct JkoptSolutionInfo {
    /// Why the solve stopped.
    pub status: JkoptStatus,
    /// Number of primal values. Zero if a mixed-integer search found no point.
    pub num_x: usize,
    /// Number of row multipliers. Zero for a mixed-integer search.
    pub num_y: usize,
    /// Objective of the point.
    pub objective: f64,
    /// Dual objective estimate, or the global bound of a mixed-integer search.
    pub bound: f64,
    /// Relative distance between the objective and the bound. For a quadratic
    /// objective each price's share of it counts at its size, so it can be
    /// larger.
    pub gap: f64,
    /// Relative violation of the constraints, or the largest absolute
    /// violation for a mixed-integer point.
    pub primal_residual: f64,
    /// Relative violation of dual feasibility. NaN for a mixed-integer search.
    pub dual_residual: f64,
    /// Iterations spent.
    pub iterations: u64,
    /// LP solves started by a mixed-integer search.
    pub nodes: u64,
    /// Wall-clock time in seconds.
    pub solve_time: f64,
}

/// Progress of a running solve. Unknown numbers are NaN.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct JkoptProgress {
    /// Iterations so far.
    pub iterations: u64,
    /// LP solves started by a mixed-integer search.
    pub nodes: u64,
    /// Objective of the best integer point.
    pub incumbent: f64,
    /// Global bound of a mixed-integer search.
    pub best_bound: f64,
}

/// A change of the problem data for jkopt_sensitivity_jvp(). A null array
/// means no change.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct JkoptProblemTangent {
    /// One entry per variable.
    pub objective: *const f64,
    /// One entry per row.
    pub row_lower: *const f64,
    /// One entry per row.
    pub row_upper: *const f64,
    /// One entry per variable.
    pub var_lower: *const f64,
    /// One entry per variable.
    pub var_upper: *const f64,
    /// One entry per stored constraint coefficient.
    pub constraints: *const f64,
    /// One entry per stored Hessian coefficient.
    pub quadratic: *const f64,
}

/// Arrays that receive a gradient with respect to the problem data from
/// jkopt_sensitivity_vjp(). A null array skips that part.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct JkoptProblemGradient {
    /// One entry per variable.
    pub objective: *mut f64,
    /// One entry per row.
    pub row_lower: *mut f64,
    /// One entry per row.
    pub row_upper: *mut f64,
    /// One entry per variable.
    pub var_lower: *mut f64,
    /// One entry per variable.
    pub var_upper: *mut f64,
    /// One entry per stored constraint coefficient.
    pub constraints: *mut f64,
    /// One entry per stored Hessian coefficient.
    pub quadratic: *mut f64,
}

/// A linear, convex quadratic or second-order cone problem.
pub struct JkoptProblem(Slot<Problem>);

/// A solver session that warm starts after its data changes.
pub struct JkoptSolver(Slot<Solver>);

/// A handle to cancel a solve and read its progress from any thread.
pub struct JkoptControl(Control);

/// The result of a solve.
pub struct JkoptSolution(Outcome);

/// Derivatives of one solution.
pub struct JkoptSensitivity {
    slot: Slot<Sensitivity>,
    // Zero tangents that carry the size of every array.
    problem: ProblemTangent,
    solution: SolutionTangent,
}

enum Outcome {
    Continuous(Solution),
    Integer(MilpSolution),
}

struct Fault(JkoptCode, String);

impl Fault {
    fn invalid(error: impl ToString) -> Self {
        Self(JkoptCode::InvalidArgument, error.to_string())
    }
}

impl From<SettingsError> for Fault {
    fn from(error: SettingsError) -> Self {
        let code = match error {
            SettingsError::NotPositive { .. } => JkoptCode::InvalidArgument,
            SettingsError::DirectFactorization => JkoptCode::Numerical,
            _ => JkoptCode::Unsupported,
        };
        Self(code, error.to_string())
    }
}

impl From<MilpError> for Fault {
    fn from(error: MilpError) -> Self {
        match error {
            MilpError::Relaxation(error) => error.into(),
            error => Self::invalid(error),
        }
    }
}

impl From<SensitivityError> for Fault {
    fn from(error: SensitivityError) -> Self {
        let code = match error {
            SensitivityError::Cones => JkoptCode::Unsupported,
            SensitivityError::DimensionMismatch { .. } => JkoptCode::InvalidArgument,
            SensitivityError::Factorization | SensitivityError::Numerical => JkoptCode::Numerical,
            _ => JkoptCode::NotDifferentiable,
        };
        Self(code, error.to_string())
    }
}

/// A value that is lost when a panic interrupts a change to it.
struct Slot<T>(Option<T>);

impl<T> Slot<T> {
    fn new(value: T) -> Self {
        Self(Some(value))
    }

    fn get(&self) -> Result<&T, Fault> {
        self.0.as_ref().ok_or_else(Self::lost)
    }

    fn change<R>(&mut self, f: impl FnOnce(&mut T) -> Result<R, Fault>) -> Result<R, Fault> {
        let mut value = self.0.take().ok_or_else(Self::lost)?;
        let result = f(&mut value);
        self.0 = Some(value);
        result
    }

    fn lost() -> Fault {
        Fault(
            JkoptCode::Panic,
            "an internal error made this handle unusable".into(),
        )
    }
}

thread_local! {
    static LAST_ERROR: RefCell<CString> = RefCell::default();
}

fn guard(f: impl FnOnce() -> Result<(), Fault>) -> JkoptCode {
    let Fault(code, message) = match catch_unwind(AssertUnwindSafe(f)) {
        Ok(Ok(())) => return JkoptCode::Ok,
        Ok(Err(fault)) => fault,
        Err(panic) => Fault(JkoptCode::Panic, describe(panic.as_ref())),
    };

    let message = CString::new(message.replace('\0', " ")).unwrap_or_default();
    // Fails only while the thread shuts down.
    let _ = LAST_ERROR.try_with(|last| last.replace(message));
    code
}

fn describe(panic: &(dyn Any + Send)) -> String {
    let text = panic
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| panic.downcast_ref::<String>().map(String::as_str));
    format!("internal error: {}", text.unwrap_or("unknown"))
}

fn null(what: &str) -> Fault {
    Fault(JkoptCode::NullPointer, format!("{what} is null"))
}

/// # Safety
/// A nonnull `pointer` must be valid for reads during `'a`.
unsafe fn read<'a, T>(pointer: *const T, what: &str) -> Result<&'a T, Fault> {
    // SAFETY: guaranteed by the caller.
    unsafe { pointer.as_ref() }.ok_or_else(|| null(what))
}

/// # Safety
/// A nonnull `pointer` must be initialized, valid and unaliased during `'a`.
unsafe fn write<'a, T>(pointer: *mut T, what: &str) -> Result<&'a mut T, Fault> {
    // SAFETY: guaranteed by the caller.
    unsafe { pointer.as_mut() }.ok_or_else(|| null(what))
}

// C callers may supply uninitialized storage, even for a struct with
// an enum field. Form a reference only to the uninitialized wrapper.
///
/// # Safety
/// A nonnull pointer must be writable and exclusive during `'a`.
unsafe fn output<'a, T>(pointer: *mut T, what: &str) -> Result<&'a mut MaybeUninit<T>, Fault> {
    // SAFETY: MaybeUninit has the same layout and accepts any initial bytes.
    unsafe { write(pointer.cast(), what) }
}

fn fits<T>(len: usize, what: &str) -> Result<(), Fault> {
    if len > isize::MAX as usize / size_of::<T>().max(1) {
        return Err(Fault::invalid(format!("{what} has an invalid length")));
    }
    Ok(())
}

/// # Safety
/// A nonnull `pointer` must be valid for reads of `len` elements during `'a`.
unsafe fn slice<'a, T>(pointer: *const T, len: usize, what: &str) -> Result<&'a [T], Fault> {
    fits::<T>(len, what)?;

    if len == 0 {
        return Ok(&[]);
    }

    if pointer.is_null() {
        return Err(null(what));
    }
    // SAFETY: the pointer is nonnull, the size fits, and the caller guarantees
    // the rest.
    Ok(unsafe { std::slice::from_raw_parts(pointer, len) })
}

/// Copies `values` to `pointer`, which can overlap nothing in Rust.
///
/// # Safety
/// A nonnull `pointer` must be valid for writes of `values.len()` elements.
unsafe fn copy(values: &[f64], pointer: *mut f64, what: &str) -> Result<(), Fault> {
    if values.is_empty() {
        return Ok(());
    }

    if pointer.is_null() {
        return Err(null(what));
    }

    // SAFETY: `values` is a live Rust slice, which caller memory cannot overlap.
    unsafe { pointer.copy_from_nonoverlapping(values.as_ptr(), values.len()) };
    Ok(())
}

/// Stores a new handle in `out`, or null if `f` fails.
///
/// # Safety
/// A nonnull `out` must be valid for writes.
unsafe fn create<T>(out: *mut *mut T, f: impl FnOnce() -> Result<T, Fault>) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let out = unsafe { output(out, "output handle") }?;
        out.write(std::ptr::null_mut());
        out.write(Box::into_raw(Box::new(f()?)));
        Ok(())
    })
}

/// # Safety
/// `handle` must be null or come from [`create`], and must not be used again.
unsafe fn release<T>(handle: *mut T) {
    if !handle.is_null() {
        guard(|| {
            // SAFETY: `create` made the handle with `Box::into_raw`.
            drop(unsafe { Box::from_raw(handle) });
            Ok(())
        });
    }
}

/// Reads bounds whose null side is absent.
///
/// # Safety
/// Nonnull pointers must be valid for reads of `len` elements.
unsafe fn bounds(
    lower: *const f64,
    upper: *const f64,
    len: usize,
    what: &str,
) -> Result<Bounds, Fault> {
    let side = |pointer: *const f64, absent: f64| -> Result<Vec<f64>, Fault> {
        if pointer.is_null() {
            fits::<f64>(len, what)?;
            return Ok(vec![absent; len]);
        }
        // SAFETY: guaranteed by the caller.
        Ok(unsafe { slice(pointer, len, what) }?.to_vec())
    };
    Bounds::new(side(lower, f64::NEG_INFINITY)?, side(upper, f64::INFINITY)?)
        .map_err(|error| Fault::invalid(format!("{what}: {error}")))
}

/// # Safety
/// `row_ptr` must be valid for `rows + 1` elements, and the other arrays for
/// `row_ptr[rows]` elements.
unsafe fn matrix(
    rows: usize,
    cols: usize,
    row_ptr: *const u32,
    col_idx: *const u32,
    values: *const f64,
) -> Result<Csr<f64>, Fault> {
    let len = rows
        .checked_add(1)
        .ok_or_else(|| Fault::invalid("too many rows"))?;

    // SAFETY: guaranteed by the caller.
    let row_ptr = unsafe { slice(row_ptr, len, "row_ptr") }?;
    let stored = row_ptr[rows] as usize;
    // SAFETY: guaranteed by the caller.
    let (col_idx, values) = unsafe {
        (
            slice(col_idx, stored, "col_idx")?,
            slice(values, stored, "values")?,
        )
    };
    Csr::from_raw_parts(
        rows,
        cols,
        row_ptr.to_vec(),
        col_idx.to_vec(),
        values.to_vec(),
    )
    .map_err(Fault::invalid)
}

/// # Safety
/// Nonnull pointers must be valid for reads.
unsafe fn settings(
    settings: *const JkoptSettings,
    control: *const JkoptControl,
) -> Result<(JkoptSettings, Settings), Fault> {
    let raw = if settings.is_null() {
        jkopt_settings_default()
    } else {
        // SAFETY: guaranteed by the caller.
        *unsafe { read(settings, "settings") }?
    };
    let time_limit = if raw.time_limit == f64::INFINITY {
        None
    } else {
        let limit = Duration::try_from_secs_f64(raw.time_limit)
            .map_err(|error| Fault::invalid(format!("time_limit: {error}")))?;
        Some(limit)
    };

    // SAFETY: guaranteed by the caller.
    let control = unsafe { control.as_ref() }.map(|control| control.0.clone());
    let settings = Settings {
        tolerance: raw.tolerance,
        iteration_limit: raw.iteration_limit,
        time_limit,
        threads: raw.threads as usize,
        control,
        ..Settings::default()
    };
    Ok((raw, settings))
}

/// Describes the last error on the calling thread. The string stays valid
/// until the next call that fails on this thread.
#[unsafe(no_mangle)]
pub extern "C" fn jkopt_last_error() -> *const c_char {
    LAST_ERROR
        .try_with(|last| last.borrow().as_ptr())
        .unwrap_or(c"".as_ptr())
}

/// Returns the default options.
#[unsafe(no_mangle)]
pub extern "C" fn jkopt_settings_default() -> JkoptSettings {
    let settings = Settings::default();
    JkoptSettings {
        method: JkoptMethod::Auto as u32,
        threads: 1,
        tolerance: settings.tolerance,
        time_limit: f64::INFINITY,
        iteration_limit: settings.iteration_limit,
        node_limit: 10_000,
    }
}

/// Creates the problem "optimize c'x subject to row_lower <= Ax <= row_upper
/// and var_lower <= x <= var_upper".
///
/// `sense` is a JkoptSense. `objective` has `num_vars` entries. The matrix is
/// in compressed sparse row form with zero-based, increasing columns per row:
/// `row_ptr` has `num_rows + 1` entries, `col_idx` and `values` have
/// `row_ptr[num_rows]`. Use infinities for absent bounds, or a null array if a
/// whole side is absent.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn jkopt_problem_new(
    sense: u32,
    num_vars: usize,
    num_rows: usize,
    objective: *const f64,
    row_ptr: *const u32,
    col_idx: *const u32,
    values: *const f64,
    row_lower: *const f64,
    row_upper: *const f64,
    var_lower: *const f64,
    var_upper: *const f64,
    out: *mut *mut JkoptProblem,
) -> JkoptCode {
    let build = || {
        let build = match sense {
            s if s == JkoptSense::Minimize as u32 => Problem::minimize,
            s if s == JkoptSense::Maximize as u32 => Problem::maximize,
            _ => return Err(Fault::invalid(format!("unknown sense {sense}"))),
        };

        // SAFETY: guaranteed by the caller.
        let (objective, a, rows, vars) = unsafe {
            (
                slice(objective, num_vars, "objective")?.to_vec(),
                matrix(num_rows, num_vars, row_ptr, col_idx, values)?,
                bounds(row_lower, row_upper, num_rows, "row bounds")?,
                bounds(var_lower, var_upper, num_vars, "variable bounds")?,
            )
        };
        let problem = build(objective, a, rows, vars).map_err(Fault::invalid)?;
        Ok(JkoptProblem(Slot::new(problem)))
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, build) }
}

/// Adds x'Qx / 2 to the objective, replacing an earlier one.
///
/// Q is the full symmetric matrix in the format of jkopt_problem_new(). It
/// must be positive semidefinite for minimization and negative semidefinite
/// for maximization, which is not checked. The problem is unchanged on error.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_problem_set_quadratic(
    problem: *mut JkoptProblem,
    row_ptr: *const u32,
    col_idx: *const u32,
    values: *const f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let problem = unsafe { write(problem, "problem") }?;
        problem.0.change(|problem| {
            let n = problem.num_vars();
            // SAFETY: guaranteed by the caller.
            let q = unsafe { matrix(n, n, row_ptr, col_idx, values) }?;
            problem.set_quadratic(q).map_err(Fault::invalid)
        })
    })
}

/// Sets the constant term of the objective.
///
/// # Safety
/// `problem` must be a live handle.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_problem_set_offset(
    problem: *mut JkoptProblem,
    offset: f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let problem = unsafe { write(problem, "problem") }?;
        problem
            .0
            .change(|problem| problem.set_offset(offset).map_err(Fault::invalid))
    })
}

/// Requires rows `first_row` to `first_row + size - 1` of Ax + offset to lie
/// in a second-order cone: the first is at least the Euclidean norm of the
/// others.
///
/// `offset` has `size` entries. The rows must have infinite bounds and belong
/// to no other cone. The problem is unchanged on error.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_problem_add_cone(
    problem: *mut JkoptProblem,
    first_row: usize,
    size: usize,
    offset: *const f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let (problem, offset) =
            unsafe { (write(problem, "problem")?, slice(offset, size, "offset")?) };
        problem.0.change(|problem| {
            let cone = SecondOrderCone::new(first_row, offset.to_vec()).map_err(Fault::invalid)?;
            problem.add_cone(cone).map_err(Fault::invalid)
        })
    })
}

/// Releases a problem. Null is ignored.
///
/// # Safety
/// `problem` must be null or a live handle, which becomes invalid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_problem_free(problem: *mut JkoptProblem) {
    // SAFETY: guaranteed by the caller.
    unsafe { release(problem) }
}

/// Creates a control that has not been cancelled.
///
/// # Safety
/// `out` must be valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_control_new(out: *mut *mut JkoptControl) -> JkoptCode {
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, || Ok(JkoptControl(Control::new()))) }
}

/// Asks the solves that use this control to stop. They return normally with
/// JKOPT_STATUS_INTERRUPTED. Can be called from any thread.
///
/// # Safety
/// `control` must be a live handle.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_control_cancel(control: *const JkoptControl) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        unsafe { read(control, "control") }?.0.cancel();
        Ok(())
    })
}

/// Withdraws a cancellation, so that the next solve can run.
///
/// # Safety
/// `control` must be a live handle.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_control_reset(control: *const JkoptControl) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        unsafe { read(control, "control") }?.0.reset();
        Ok(())
    })
}

/// Reads the progress of the solve that uses this control. Can be called from
/// any thread.
///
/// # Safety
/// `control` must be a live handle and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_control_progress(
    control: *const JkoptControl,
    out: *mut JkoptProgress,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let progress = unsafe { read(control, "control") }?.0.progress();
        // SAFETY: guaranteed by the caller.
        unsafe { output(out, "progress") }?.write(JkoptProgress {
            iterations: progress.iterations,
            nodes: progress.nodes,
            incumbent: progress.incumbent.unwrap_or(f64::NAN),
            best_bound: progress.best_bound.unwrap_or(f64::NAN),
        });
        Ok(())
    })
}

/// Releases a control. Solves that use it continue. Null is ignored.
///
/// # Safety
/// `control` must be null or a live handle, which becomes invalid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_control_free(control: *mut JkoptControl) {
    // SAFETY: guaranteed by the caller.
    unsafe { release(control) }
}

/// Creates a solver session for a continuous problem. Null `settings` mean
/// the defaults, and `control` can be null.
///
/// # Safety
/// Nonnull handles must be live and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_new(
    problem: *const JkoptProblem,
    settings: *const JkoptSettings,
    control: *const JkoptControl,
    out: *mut *mut JkoptSolver,
) -> JkoptCode {
    let build = || {
        // SAFETY: guaranteed by the caller.
        let (problem, (raw, settings)) = unsafe {
            (
                read(problem, "problem")?,
                self::settings(settings, control)?,
            )
        };
        let problem = problem.0.get()?;
        let solver = match raw.method {
            // Only the first-order method handles cones.
            m if m == JkoptMethod::Auto as u32 && problem.cones().is_empty() => {
                Solver::new_auto(problem, settings)
            }
            m if m == JkoptMethod::Auto as u32 => Solver::new(problem, settings),
            m if m == JkoptMethod::Pdhg as u32 => Solver::new(problem, settings),
            m if m == JkoptMethod::Simplex as u32 => Solver::new_simplex(problem, settings),
            m if m == JkoptMethod::Direct as u32 => Solver::new_direct(problem, settings),
            m => return Err(Fault::invalid(format!("unknown method {m}"))),
        };
        Ok(JkoptSolver(Slot::new(solver?)))
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, build) }
}

/// Replaces the objective coefficients, one per variable. The next solve
/// starts from the last point.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_set_objective(
    solver: *mut JkoptSolver,
    objective: *const f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let solver = unsafe { write(solver, "solver") }?;
        solver.0.change(|solver| {
            let n = solver.problem().num_vars();
            // SAFETY: guaranteed by the caller.
            let objective = unsafe { slice(objective, n, "objective") }?;
            solver
                .set_objective(objective.to_vec())
                .map_err(Fault::invalid)
        })
    })
}

/// Replaces the row bounds, one pair per row. A null side becomes absent. The
/// next solve starts from the last point.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_set_row_bounds(
    solver: *mut JkoptSolver,
    lower: *const f64,
    upper: *const f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let solver = unsafe { write(solver, "solver") }?;
        solver.0.change(|solver| {
            let m = solver.problem().num_rows();
            // SAFETY: guaranteed by the caller.
            let rows = unsafe { bounds(lower, upper, m, "row bounds") }?;
            solver.set_row_bounds(rows).map_err(Fault::invalid)
        })
    })
}

/// Replaces the variable bounds, one pair per variable. A null side becomes
/// absent. The next solve starts from the last point.
///
/// # Safety
/// Pointers must be valid for the stated sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_set_var_bounds(
    solver: *mut JkoptSolver,
    lower: *const f64,
    upper: *const f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let solver = unsafe { write(solver, "solver") }?;
        solver.0.change(|solver| {
            let n = solver.problem().num_vars();
            // SAFETY: guaranteed by the caller.
            let vars = unsafe { bounds(lower, upper, n, "variable bounds") }?;
            solver.set_var_bounds(vars).map_err(Fault::invalid)
        })
    })
}

/// Solves the current problem. Check the status of the solution, since a
/// solve that stopped early also returns JKOPT_CODE_OK.
///
/// # Safety
/// `solver` must be a live handle and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_solve(
    solver: *mut JkoptSolver,
    out: *mut *mut JkoptSolution,
) -> JkoptCode {
    let solve = || {
        // SAFETY: guaranteed by the caller.
        let solver = unsafe { write(solver, "solver") }?;
        let solution = solver.0.change(|solver| Ok(solver.solve()))?;
        Ok(JkoptSolution(Outcome::Continuous(solution)))
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, solve) }
}

/// Copies the problem of a session with its current data, for example to
/// differentiate the last solution.
///
/// # Safety
/// `solver` must be a live handle and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_problem(
    solver: *const JkoptSolver,
    out: *mut *mut JkoptProblem,
) -> JkoptCode {
    let copy = || {
        // SAFETY: guaranteed by the caller.
        let solver = unsafe { read(solver, "solver") }?;
        Ok(JkoptProblem(Slot::new(solver.0.get()?.problem().clone())))
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, copy) }
}

/// Releases a solver session. Null is ignored.
///
/// # Safety
/// `solver` must be null or a live handle, which becomes invalid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solver_free(solver: *mut JkoptSolver) {
    // SAFETY: guaranteed by the caller.
    unsafe { release(solver) }
}

/// Solves a linear problem in which the `num_integers` variables listed in
/// `integers`, counted from zero, must be whole numbers. Null `settings` mean
/// the defaults, and `control` can be null.
///
/// # Safety
/// Nonnull handles must be live, `integers` valid for `num_integers` entries
/// and `out` for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solve_milp(
    problem: *const JkoptProblem,
    integers: *const usize,
    num_integers: usize,
    settings: *const JkoptSettings,
    control: *const JkoptControl,
    out: *mut *mut JkoptSolution,
) -> JkoptCode {
    let solve = || {
        // SAFETY: guaranteed by the caller.
        let (problem, integers, (raw, settings)) = unsafe {
            (
                read(problem, "problem")?,
                slice(integers, num_integers, "integers")?,
                self::settings(settings, control)?,
            )
        };
        let solution = solve_milp(problem.0.get()?, integers, settings, raw.node_limit)?;
        Ok(JkoptSolution(Outcome::Integer(solution)))
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, solve) }
}

impl Outcome {
    fn info(&self) -> JkoptSolutionInfo {
        match self {
            Self::Continuous(solution) => JkoptSolutionInfo {
                status: match solution.status {
                    Status::Optimal => JkoptStatus::Optimal,
                    Status::Infeasible => JkoptStatus::Infeasible,
                    Status::Unbounded => JkoptStatus::Unbounded,
                    Status::IterationLimit => JkoptStatus::IterationLimit,
                    Status::TimeLimit => JkoptStatus::TimeLimit,
                    Status::Interrupted => JkoptStatus::Interrupted,
                    Status::NumericalError => JkoptStatus::NumericalError,
                    _ => JkoptStatus::OtherError,
                },
                num_x: solution.x.len(),
                num_y: solution.y.len(),
                objective: solution.objective,
                bound: solution.dual_objective,
                gap: solution.residuals.gap,
                primal_residual: solution.residuals.primal,
                dual_residual: solution.residuals.dual,
                iterations: solution.iterations,
                nodes: 0,
                solve_time: solution.solve_time.as_secs_f64(),
            },
            Self::Integer(solution) => {
                let point = solution.incumbent.as_ref();
                JkoptSolutionInfo {
                    status: match solution.status {
                        MilpStatus::Optimal => JkoptStatus::Optimal,
                        MilpStatus::Infeasible => JkoptStatus::Infeasible,
                        MilpStatus::NodeLimit => JkoptStatus::NodeLimit,
                        MilpStatus::IterationLimit => JkoptStatus::IterationLimit,
                        MilpStatus::TimeLimit => JkoptStatus::TimeLimit,
                        MilpStatus::Interrupted => JkoptStatus::Interrupted,
                        MilpStatus::UnboundedRelaxation => JkoptStatus::Unbounded,
                        MilpStatus::NumericalError => JkoptStatus::NumericalError,
                        _ => JkoptStatus::OtherError,
                    },
                    num_x: point.map_or(0, |p| p.x.len()),
                    num_y: 0,
                    objective: point.map_or(f64::NAN, |p| p.objective),
                    bound: solution.best_bound.unwrap_or(f64::NAN),
                    gap: solution.gap.unwrap_or(f64::NAN),
                    primal_residual: point.map_or(f64::NAN, |p| p.violation),
                    dual_residual: f64::NAN,
                    iterations: solution.iterations,
                    nodes: solution.nodes,
                    solve_time: solution.solve_time.as_secs_f64(),
                }
            }
        }
    }

    fn x(&self) -> &[f64] {
        match self {
            Self::Continuous(solution) => &solution.x,
            Self::Integer(solution) => solution.incumbent.as_ref().map_or(&[], |p| &p.x),
        }
    }

    fn y(&self) -> &[f64] {
        match self {
            Self::Continuous(solution) => &solution.y,
            Self::Integer(_) => &[],
        }
    }
}

/// Writes a summary of the solution.
///
/// # Safety
/// `solution` must be a live handle and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solution_info(
    solution: *const JkoptSolution,
    out: *mut JkoptSolutionInfo,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let info = unsafe { read(solution, "solution") }?.0.info();
        // SAFETY: guaranteed by the caller.
        unsafe { output(out, "solution info") }?.write(info);
        Ok(())
    })
}

fn same(expected: usize, found: usize) -> Result<(), Fault> {
    if expected != found {
        return Err(Fault::invalid(format!(
            "the array has {found} entries, expected {expected}"
        )));
    }
    Ok(())
}

/// Copies the primal values. `len` must equal `num_x` of the summary.
///
/// # Safety
/// `solution` must be a live handle and `out` valid for `len` writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solution_x(
    solution: *const JkoptSolution,
    out: *mut f64,
    len: usize,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let x = unsafe { read(solution, "solution") }?.0.x();
        same(x.len(), len)?;
        // SAFETY: the length matches, and the caller guarantees the rest.
        unsafe { copy(x, out, "output array") }
    })
}

/// Copies the row multipliers. `len` must equal `num_y` of the summary.
///
/// Reduced costs are c + Qx - A'y. When minimizing, a positive multiplier
/// marks an active lower bound.
///
/// # Safety
/// `solution` must be a live handle and `out` valid for `len` writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solution_y(
    solution: *const JkoptSolution,
    out: *mut f64,
    len: usize,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let y = unsafe { read(solution, "solution") }?.0.y();
        same(y.len(), len)?;
        // SAFETY: the length matches, and the caller guarantees the rest.
        unsafe { copy(y, out, "output array") }
    })
}

/// Releases a solution. Null is ignored.
///
/// # Safety
/// `solution` must be null or a live handle, which becomes invalid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_solution_free(solution: *mut JkoptSolution) {
    // SAFETY: guaranteed by the caller.
    unsafe { release(solution) }
}

/// Prepares the derivatives of an optimal solution of a linear or convex
/// quadratic problem. `problem` must hold the data that was solved; see
/// jkopt_solver_problem().
///
/// Returns JKOPT_CODE_NOT_DIFFERENTIABLE if the solution is not unique, if a
/// constraint is active with a zero multiplier, or if the solution is too
/// inaccurate.
///
/// # Safety
/// Handles must be live and `out` valid for writes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_sensitivity_new(
    problem: *const JkoptProblem,
    solution: *const JkoptSolution,
    out: *mut *mut JkoptSensitivity,
) -> JkoptCode {
    let build = || {
        // SAFETY: guaranteed by the caller.
        let (problem, solution) =
            unsafe { (read(problem, "problem")?, read(solution, "solution")?) };
        let problem = problem.0.get()?;
        let Outcome::Continuous(solution) = &solution.0 else {
            return Err(Fault(
                JkoptCode::Unsupported,
                "mixed-integer solutions have no derivatives".into(),
            ));
        };
        Ok(JkoptSensitivity {
            slot: Slot::new(Sensitivity::new(problem, solution)?),
            problem: ProblemTangent::zeros(problem),
            solution: SolutionTangent::zeros(problem),
        })
    };
    // SAFETY: guaranteed by the caller.
    unsafe { create(out, build) }
}

/// Forward mode: writes the first-order change of the solution when the data
/// changes by `change`.
///
/// Move both bounds of an equality together. `x` receives one entry per
/// variable, `y` one per row and `objective` one number. Null outputs are
/// skipped.
///
/// # Safety
/// `sensitivity` must be a live handle, and the arrays valid for the stated
/// sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_sensitivity_jvp(
    sensitivity: *mut JkoptSensitivity,
    change: *const JkoptProblemTangent,
    x: *mut f64,
    y: *mut f64,
    objective: *mut f64,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let (sensitivity, raw) =
            unsafe { (write(sensitivity, "sensitivity")?, read(change, "change")?) };

        let change = &mut sensitivity.problem;

        for (values, pointer) in [
            (&mut change.objective, raw.objective),
            (&mut change.row_lower, raw.row_lower),
            (&mut change.row_upper, raw.row_upper),
            (&mut change.var_lower, raw.var_lower),
            (&mut change.var_upper, raw.var_upper),
            (&mut change.constraints, raw.constraints),
            (&mut change.quadratic, raw.quadratic),
        ] {
            if pointer.is_null() {
                values.fill(0.);
            } else {
                // SAFETY: guaranteed by the caller.
                let input = unsafe { slice(pointer, values.len(), "change") }?;
                values.copy_from_slice(input);
            }
        }

        let result = sensitivity.slot.change(|s| Ok(s.jvp(change)?))?;

        for (values, pointer) in [
            (result.x.as_slice(), x),
            (&result.y, y),
            (&[result.objective], objective),
        ] {
            if !pointer.is_null() {
                // SAFETY: guaranteed by the caller.
                unsafe { copy(values, pointer, "output array") }?;
            }
        }
        Ok(())
    })
}

/// Reverse mode: writes the gradient of a scalar with respect to the problem
/// data, given its gradient with respect to the solution.
///
/// `x` has one entry per variable and `y` one per row. Null means zero. Only
/// active bounds have a nonzero gradient. For an equality, add the gradients
/// of both bounds.
///
/// # Safety
/// `sensitivity` must be a live handle, and the arrays valid for the stated
/// sizes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_sensitivity_vjp(
    sensitivity: *mut JkoptSensitivity,
    x: *const f64,
    y: *const f64,
    objective: f64,
    gradient: *const JkoptProblemGradient,
) -> JkoptCode {
    guard(|| {
        // SAFETY: guaranteed by the caller.
        let (sensitivity, out) = unsafe {
            (
                write(sensitivity, "sensitivity")?,
                read(gradient, "gradient")?,
            )
        };

        let upstream = &mut sensitivity.solution;
        upstream.objective = objective;

        for (values, pointer) in [(&mut upstream.x, x), (&mut upstream.y, y)] {
            if pointer.is_null() {
                values.fill(0.);
            } else {
                // SAFETY: guaranteed by the caller.
                let input = unsafe { slice(pointer, values.len(), "upstream") }?;
                values.copy_from_slice(input);
            }
        }

        let result = sensitivity.slot.change(|s| Ok(s.vjp(upstream)?))?;

        for (values, pointer) in [
            (&result.objective, out.objective),
            (&result.row_lower, out.row_lower),
            (&result.row_upper, out.row_upper),
            (&result.var_lower, out.var_lower),
            (&result.var_upper, out.var_upper),
            (&result.constraints, out.constraints),
            (&result.quadratic, out.quadratic),
        ] {
            if !pointer.is_null() {
                // SAFETY: guaranteed by the caller.
                unsafe { copy(values, pointer, "output array") }?;
            }
        }
        Ok(())
    })
}

/// Releases derivatives. Null is ignored.
///
/// # Safety
/// `sensitivity` must be null or a live handle, which becomes invalid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_sensitivity_free(sensitivity: *mut JkoptSensitivity) {
    // SAFETY: guaranteed by the caller.
    unsafe { release(sensitivity) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_panic_becomes_a_code_and_disables_the_handle() {
        let mut slot = Slot::new(1);
        let code = guard(|| slot.change(|_| -> Result<(), Fault> { panic!("broken") }));
        assert_eq!(code, JkoptCode::Panic);
        let message = LAST_ERROR.with_borrow(|last| last.clone());
        assert_eq!(message.to_str().unwrap(), "internal error: broken");
        assert_eq!(guard(|| slot.change(|_| Ok(()))), JkoptCode::Panic);
        assert_eq!(guard(|| slot.get().map(|_| ())), JkoptCode::Panic);

        // An ordinary error keeps the handle usable.
        let mut slot = Slot::new(1);
        let code = guard(|| slot.change(|_| Err::<(), _>(Fault::invalid("bad"))));
        assert_eq!(code, JkoptCode::InvalidArgument);
        assert_eq!(guard(|| slot.change(|_| Ok(()))), JkoptCode::Ok);
    }
}
