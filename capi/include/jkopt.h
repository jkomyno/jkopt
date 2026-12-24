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

// Owned game results. Release with jkopt_game_free().
typedef struct JkoptGameSolution JkoptGameSolution;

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

// Route menus in member-major order. All square IDs are unsigned.
typedef struct JkoptMenus {
  // Number of members.
  size_t members;
  // Number of routes per member, length members.
  const size_t *counts;
  // Member, route, turn ordering. Includes each route's starting square.
  const uint32_t *squares;
  // Must equal sum(counts) times (turns + 1).
  size_t length;
} JkoptMenus;

// Inputs for one simultaneous game. Arrays are borrowed only during the call.
typedef struct JkoptGame {
  // Number of moves, excluding the initial position.
  size_t turns;
  // Maximizing side.
  struct JkoptMenus taggers;
  // Minimizing side.
  struct JkoptMenus runners;
  // Absorbing squares. Every runner must reach one if nonempty.
  const uint32_t *safe;
  // Number of absorbing squares.
  size_t num_safe;
  // Zero for repeated contact, one for distinct runners.
  uint32_t distinct;
} JkoptGame;

// All pointers are read-only and valid until the solution is released.
// Joint actions are in lexicographic order, last member varying fastest.
typedef struct JkoptGameInfo {
  // Number of tagger joint actions.
  size_t rows;
  // Number of runner joint actions.
  size_t cols;
  // Tagger probabilities, length rows.
  const double *taggers;
  // Runner probabilities, length cols.
  const double *runners;
  // Row-major payoff matrix of length rows times cols.
  const double *payoff;
  // Worst expected damage guaranteed by the taggers.
  double lower;
  // Worst expected damage conceded by the runners.
  double upper;
} JkoptGameInfo;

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

// Solve with single-thread CPU simplex. Null options select defaults.
// Method and node_limit are ignored. A stopped solve returns an error and no policy.
//
// # Safety
// The descriptor and its arrays must be readable for the stated lengths.
// Optional settings and control must be live. The output must be writable.
enum JkoptCode jkopt_game_solve(const struct JkoptGame *raw,
                                const struct JkoptSettings *options,
                                const struct JkoptControl *control,
                                struct JkoptGameSolution **out);

// Borrow the strategies, score matrix and bounds.
//
// # Safety
// The handle must be live and out must be writable.
enum JkoptCode jkopt_game_info(const struct JkoptGameSolution *solution, struct JkoptGameInfo *out);

// Sample one team using a uniform draw in [0,1). Side 0 selects taggers, 1 runners.
//
// # Safety
// The solution must be live. Choices must be writable for members entries.
enum JkoptCode jkopt_game_sample(const struct JkoptGameSolution *solution,
                                 uint32_t side,
                                 double draw,
                                 size_t *choices,
                                 size_t members);

// Replay chosen routes. SIZE_MAX denotes no escape.
//
// # Safety
// The descriptor and arrays must be readable. Choices a and b have one entry per
// tagger and runner respectively. Both outputs need one writable entry per runner.
enum JkoptCode jkopt_game_score(const struct JkoptGame *raw,
                                const size_t *a,
                                const size_t *b,
                                size_t *damage,
                                size_t *escaped_at);

// Enumerate directed routes into caller storage. No partial menu is returned.
//
// # Safety
// edges has two square IDs per edge, safe has num_safe IDs, paths has space
// for capacity times (turns + 1) IDs and count receives the number of routes.
enum JkoptCode jkopt_game_routes(const uint32_t *edges,
                                 size_t num_edges,
                                 uint32_t start,
                                 const uint32_t *safe,
                                 size_t num_safe,
                                 size_t turns,
                                 uint32_t *paths,
                                 size_t capacity,
                                 size_t *count);

// Release the solution and invalidate all borrowed views.
//
// # Safety
// The handle must be live or null and cannot be used after release.
void jkopt_game_free(struct JkoptGameSolution *solution);

#ifdef __cplusplus
}  // extern "C"
#endif  // __cplusplus

#endif  /* JKOPT_H */
