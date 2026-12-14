/*
 * C interface to the jkopt solver.
 *
 * Generated from capi/src/lib.rs by `mise run c-header`. Do not edit.
 *
 * Functions return JKOPT_CODE_OK or an error code, and jkopt_last_error()
 * then describes the error. A function with an output handle creates it, or
 * sets it to null on error. The caller releases it with the jkopt_*_free
 * function of its type. Handles copy the data they are given and can be
 * released in any order.
 *
 * Use a handle from one thread at a time, except JkoptControl, which any
 * number of threads can share. Different handles can be used in parallel.
 *
 * Array arguments without a length have the size stated in their description.
 * They must be valid for that many elements. Output storage can be
 * uninitialized. It must be writable and must not overlap other arguments.
 * Keep handles live until all calls using them have returned.
 */

#ifndef JKOPT_H
#define JKOPT_H

#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

// The outcome of a call. New codes can be added at the end.
typedef enum JkoptCode {
  // The call succeeded. A solve that stopped early also returns this code
  // and reports why in its status.
  JKOPT_CODE_OK = 0,
  // A required pointer is null.
  JKOPT_CODE_NULL_POINTER = 1,
  // A value or dimension is invalid.
  JKOPT_CODE_INVALID_ARGUMENT = 2,
  // This method or build cannot handle the request.
  JKOPT_CODE_UNSUPPORTED = 3,
  // The solution has no derivative, or is too inaccurate to tell.
  JKOPT_CODE_NOT_DIFFERENTIABLE = 4,
  // A factorization or derivative failed numerically.
  JKOPT_CODE_NUMERICAL = 5,
  // An internal error. Free the handles involved in the call.
  JKOPT_CODE_PANIC = 6,
} JkoptCode;

// Why a solve stopped. New values can be added at the end.
typedef enum JkoptStatus {
  // Solved to the tolerance.
  JKOPT_STATUS_OPTIMAL = 0,
  // No point satisfies the constraints.
  JKOPT_STATUS_INFEASIBLE = 1,
  // The objective, or the relaxation of a mixed-integer problem, is
  // unbounded.
  JKOPT_STATUS_UNBOUNDED = 2,
  // The iteration limit was reached.
  JKOPT_STATUS_ITERATION_LIMIT = 3,
  // The time limit was reached.
  JKOPT_STATUS_TIME_LIMIT = 4,
  // The node limit of a mixed-integer search was reached.
  JKOPT_STATUS_NODE_LIMIT = 5,
  // The solve was cancelled through its control.
  JKOPT_STATUS_INTERRUPTED = 6,
  // The solver could not verify a result.
  JKOPT_STATUS_NUMERICAL_ERROR = 7,
  // Any other failure.
  JKOPT_STATUS_OTHER_ERROR = 8,
} JkoptStatus;

// Direction of the objective.
typedef enum JkoptSense {
  // Minimize the objective.
  JKOPT_SENSE_MINIMIZE = 0,
  // Maximize the objective.
  JKOPT_SENSE_MAXIMIZE = 1,
} JkoptSense;

// Algorithm for continuous problems.
typedef enum JkoptMethod {
  // Choose from the structure of the problem.
  JKOPT_METHOD_AUTO = 0,
  // First-order method for linear, quadratic and conic problems.
  JKOPT_METHOD_PDHG = 1,
  // Revised simplex for linear problems.
  JKOPT_METHOD_SIMPLEX = 2,
  // Sparse factorization for linear and quadratic problems.
  JKOPT_METHOD_DIRECT = 3,
} JkoptMethod;

// A handle to cancel a solve and read its progress from any thread.
typedef struct JkoptControl JkoptControl;

// A linear, convex quadratic or second-order cone problem.
typedef struct JkoptProblem JkoptProblem;

// Derivatives of one solution.
typedef struct JkoptSensitivity JkoptSensitivity;

// The result of a solve.
typedef struct JkoptSolution JkoptSolution;

// A solver session that warm starts after its data changes.
typedef struct JkoptSolver JkoptSolver;

// Solver options. Start from jkopt_settings_default().
typedef struct JkoptSettings {
  // A JkoptMethod. Ignored by jkopt_solve_milp().
  uint32_t method;
  // CPU threads.
  uint32_t threads;
  // Relative optimality tolerance, or relative gap of a mixed-integer
  // search.
  double tolerance;
  // Wall-clock limit in seconds. Infinity means no limit.
  double time_limit;
  // Largest number of iterations.
  uint64_t iteration_limit;
  // Largest number of LP solves of a mixed-integer search.
  uint64_t node_limit;
} JkoptSettings;

// Progress of a running solve. Unknown numbers are NaN.
typedef struct JkoptProgress {
  // Iterations so far.
  uint64_t iterations;
  // LP solves started by a mixed-integer search.
  uint64_t nodes;
  // Objective of the best integer point.
  double incumbent;
  // Global bound of a mixed-integer search.
  double best_bound;
} JkoptProgress;

// Summary of a solution. Unknown numbers are NaN.
typedef struct JkoptSolutionInfo {
  // Why the solve stopped.
  enum JkoptStatus status;
  // Number of primal values. Zero if a mixed-integer search found no point.
  size_t num_x;
  // Number of row multipliers. Zero for a mixed-integer search.
  size_t num_y;
  // Objective of the point.
  double objective;
  // Dual objective estimate, or the global bound of a mixed-integer search.
  double bound;
  // Relative distance between the objective and the bound. For a quadratic
  // objective each price's share of it counts at its size, so it can be
  // larger.
  double gap;
  // Relative violation of the constraints, or the largest absolute
  // violation for a mixed-integer point.
  double primal_residual;
  // Relative violation of dual feasibility. NaN for a mixed-integer search.
  double dual_residual;
  // Iterations spent.
  uint64_t iterations;
  // LP solves started by a mixed-integer search.
  uint64_t nodes;
  // Wall-clock time in seconds.
  double solve_time;
} JkoptSolutionInfo;

// A change of the problem data for jkopt_sensitivity_jvp(). A null array
// means no change.
typedef struct JkoptProblemTangent {
  // One entry per variable.
  const double *objective;
  // One entry per row.
  const double *row_lower;
  // One entry per row.
  const double *row_upper;
  // One entry per variable.
  const double *var_lower;
  // One entry per variable.
  const double *var_upper;
  // One entry per stored constraint coefficient.
  const double *constraints;
  // One entry per stored Hessian coefficient.
  const double *quadratic;
} JkoptProblemTangent;

// Arrays that receive a gradient with respect to the problem data from
// jkopt_sensitivity_vjp(). A null array skips that part.
typedef struct JkoptProblemGradient {
  // One entry per variable.
  double *objective;
  // One entry per row.
  double *row_lower;
  // One entry per row.
  double *row_upper;
  // One entry per variable.
  double *var_lower;
  // One entry per variable.
  double *var_upper;
  // One entry per stored constraint coefficient.
  double *constraints;
  // One entry per stored Hessian coefficient.
  double *quadratic;
} JkoptProblemGradient;

#ifdef __cplusplus
extern "C" {
#endif // __cplusplus

// Describes the last error on the calling thread. The string stays valid
// until the next call that fails on this thread.
const char *jkopt_last_error(void);

// Returns the default options.
struct JkoptSettings jkopt_settings_default(void);

// Creates the problem "optimize c'x subject to row_lower <= Ax <= row_upper
// and var_lower <= x <= var_upper".
//
// `sense` is a JkoptSense. `objective` has `num_vars` entries. The matrix is
// in compressed sparse row form with zero-based, increasing columns per row:
// `row_ptr` has `num_rows + 1` entries, `col_idx` and `values` have
// `row_ptr[num_rows]`. Use infinities for absent bounds, or a null array if a
// whole side is absent.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_problem_new(uint32_t sense,
                                 size_t num_vars,
                                 size_t num_rows,
                                 const double *objective,
                                 const uint32_t *row_ptr,
                                 const uint32_t *col_idx,
                                 const double *values,
                                 const double *row_lower,
                                 const double *row_upper,
                                 const double *var_lower,
                                 const double *var_upper,
                                 struct JkoptProblem **out);

// Adds x'Qx / 2 to the objective, replacing an earlier one.
//
// Q is the full symmetric matrix in the format of jkopt_problem_new(). It
// must be positive semidefinite for minimization and negative semidefinite
// for maximization, which is not checked. The problem is unchanged on error.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_problem_set_quadratic(struct JkoptProblem *problem,
                                           const uint32_t *row_ptr,
                                           const uint32_t *col_idx,
                                           const double *values);

// Sets the constant term of the objective.
//
// # Safety
// `problem` must be a live handle.
enum JkoptCode jkopt_problem_set_offset(struct JkoptProblem *problem, double offset);

// Requires rows `first_row` to `first_row + size - 1` of Ax + offset to lie
// in a second-order cone: the first is at least the Euclidean norm of the
// others.
//
// `offset` has `size` entries. The rows must have infinite bounds and belong
// to no other cone. The problem is unchanged on error.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_problem_add_cone(struct JkoptProblem *problem,
                                      size_t first_row,
                                      size_t size,
                                      const double *offset);

// Releases a problem. Null is ignored.
//
// # Safety
// `problem` must be null or a live handle, which becomes invalid.
void jkopt_problem_free(struct JkoptProblem *problem);

// Creates a control that has not been cancelled.
//
// # Safety
// `out` must be valid for writes.
enum JkoptCode jkopt_control_new(struct JkoptControl **out);

// Asks the solves that use this control to stop. They return normally with
// JKOPT_STATUS_INTERRUPTED. Can be called from any thread.
//
// # Safety
// `control` must be a live handle.
enum JkoptCode jkopt_control_cancel(const struct JkoptControl *control);

// Withdraws a cancellation, so that the next solve can run.
//
// # Safety
// `control` must be a live handle.
enum JkoptCode jkopt_control_reset(const struct JkoptControl *control);

// Reads the progress of the solve that uses this control. Can be called from
// any thread.
//
// # Safety
// `control` must be a live handle and `out` valid for writes.
enum JkoptCode jkopt_control_progress(const struct JkoptControl *control,
                                      struct JkoptProgress *out);

// Releases a control. Solves that use it continue. Null is ignored.
//
// # Safety
// `control` must be null or a live handle, which becomes invalid.
void jkopt_control_free(struct JkoptControl *control);

// Creates a solver session for a continuous problem. Null `settings` mean
// the defaults, and `control` can be null.
//
// # Safety
// Nonnull handles must be live and `out` valid for writes.
enum JkoptCode jkopt_solver_new(const struct JkoptProblem *problem,
                                const struct JkoptSettings *settings,
                                const struct JkoptControl *control,
                                struct JkoptSolver **out);

// Replaces the objective coefficients, one per variable. The next solve
// starts from the last point.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_solver_set_objective(struct JkoptSolver *solver, const double *objective);

// Replaces the row bounds, one pair per row. A null side becomes absent. The
// next solve starts from the last point.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_solver_set_row_bounds(struct JkoptSolver *solver,
                                           const double *lower,
                                           const double *upper);

// Replaces the variable bounds, one pair per variable. A null side becomes
// absent. The next solve starts from the last point.
//
// # Safety
// Pointers must be valid for the stated sizes.
enum JkoptCode jkopt_solver_set_var_bounds(struct JkoptSolver *solver,
                                           const double *lower,
                                           const double *upper);

// Solves the current problem. Check the status of the solution, since a
// solve that stopped early also returns JKOPT_CODE_OK.
//
// # Safety
// `solver` must be a live handle and `out` valid for writes.
enum JkoptCode jkopt_solver_solve(struct JkoptSolver *solver, struct JkoptSolution **out);

// Copies the problem of a session with its current data, for example to
// differentiate the last solution.
//
// # Safety
// `solver` must be a live handle and `out` valid for writes.
enum JkoptCode jkopt_solver_problem(const struct JkoptSolver *solver, struct JkoptProblem **out);

// Releases a solver session. Null is ignored.
//
// # Safety
// `solver` must be null or a live handle, which becomes invalid.
void jkopt_solver_free(struct JkoptSolver *solver);

// Solves a linear problem in which the `num_integers` variables listed in
// `integers`, counted from zero, must be whole numbers. Null `settings` mean
// the defaults, and `control` can be null.
//
// # Safety
// Nonnull handles must be live, `integers` valid for `num_integers` entries
// and `out` for writes.
enum JkoptCode jkopt_solve_milp(const struct JkoptProblem *problem,
                                const size_t *integers,
                                size_t num_integers,
                                const struct JkoptSettings *settings,
                                const struct JkoptControl *control,
                                struct JkoptSolution **out);

// Writes a summary of the solution.
//
// # Safety
// `solution` must be a live handle and `out` valid for writes.
enum JkoptCode jkopt_solution_info(const struct JkoptSolution *solution,
                                   struct JkoptSolutionInfo *out);

// Copies the primal values. `len` must equal `num_x` of the summary.
//
// # Safety
// `solution` must be a live handle and `out` valid for `len` writes.
enum JkoptCode jkopt_solution_x(const struct JkoptSolution *solution, double *out, size_t len);

// Copies the row multipliers. `len` must equal `num_y` of the summary.
//
// Reduced costs are c + Qx - A'y. When minimizing, a positive multiplier
// marks an active lower bound.
//
// # Safety
// `solution` must be a live handle and `out` valid for `len` writes.
enum JkoptCode jkopt_solution_y(const struct JkoptSolution *solution, double *out, size_t len);

// Releases a solution. Null is ignored.
//
// # Safety
// `solution` must be null or a live handle, which becomes invalid.
void jkopt_solution_free(struct JkoptSolution *solution);

// Prepares the derivatives of an optimal solution of a linear or convex
// quadratic problem. `problem` must hold the data that was solved; see
// jkopt_solver_problem().
//
// Returns JKOPT_CODE_NOT_DIFFERENTIABLE if the solution is not unique, if a
// constraint is active with a zero multiplier, or if the solution is too
// inaccurate.
//
// # Safety
// Handles must be live and `out` valid for writes.
enum JkoptCode jkopt_sensitivity_new(const struct JkoptProblem *problem,
                                     const struct JkoptSolution *solution,
                                     struct JkoptSensitivity **out);

// Forward mode: writes the first-order change of the solution when the data
// changes by `change`.
//
// Move both bounds of an equality together. `x` receives one entry per
// variable, `y` one per row and `objective` one number. Null outputs are
// skipped.
//
// # Safety
// `sensitivity` must be a live handle, and the arrays valid for the stated
// sizes.
enum JkoptCode jkopt_sensitivity_jvp(struct JkoptSensitivity *sensitivity,
                                     const struct JkoptProblemTangent *change,
                                     double *x,
                                     double *y,
                                     double *objective);

// Reverse mode: writes the gradient of a scalar with respect to the problem
// data, given its gradient with respect to the solution.
//
// `x` has one entry per variable and `y` one per row. Null means zero. Only
// active bounds have a nonzero gradient. For an equality, add the gradients
// of both bounds.
//
// # Safety
// `sensitivity` must be a live handle, and the arrays valid for the stated
// sizes.
enum JkoptCode jkopt_sensitivity_vjp(struct JkoptSensitivity *sensitivity,
                                     const double *x,
                                     const double *y,
                                     double objective,
                                     const struct JkoptProblemGradient *gradient);

// Releases derivatives. Null is ignored.
//
// # Safety
// `sensitivity` must be null or a live handle, which becomes invalid.
void jkopt_sensitivity_free(struct JkoptSensitivity *sensitivity);

#ifdef __cplusplus
}  // extern "C"
#endif  // __cplusplus

#endif  /* JKOPT_H */
