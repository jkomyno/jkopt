/* Exercise the C interface. Also compiled as C++ by `mise run check-c`. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/jkopt.h"

#define CHECK(condition)                                                      \
    do {                                                                      \
        if (!(condition)) {                                                   \
            fprintf(stderr, "%s:%d: %s (last error: %s)\n", __FILE__,         \
                    __LINE__, #condition, jkopt_last_error());                \
            exit(1);                                                          \
        }                                                                     \
    } while (0)
#define OK(call) CHECK((call) == JKOPT_CODE_OK)

static int near(double a, double b) { return fabs(a - b) < 1e-6; }

/* minimize -x - 2y  subject to  x + y <= 4,  x + 3y <= 6,  x, y >= 0 */
static JkoptProblem *linear(void) {
    const double objective[] = {-1, -2}, values[] = {1, 1, 1, 3};
    const double row_upper[] = {4, 6}, var_lower[] = {0, 0};
    const uint32_t row_ptr[] = {0, 2, 4}, col_idx[] = {0, 1, 0, 1};
    JkoptProblem *problem = NULL;
    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 2, 2, objective, row_ptr, col_idx,
                         values, NULL, row_upper, var_lower, NULL, &problem));
    return problem;
}

static void solve_update_and_cancel(void) {
    JkoptProblem *problem = linear();
    JkoptSettings settings = jkopt_settings_default();
    JkoptControl *control = NULL;
    JkoptSolver *solver = NULL;
    JkoptSolution *solution = NULL;
    JkoptSolutionInfo info;
    JkoptProgress progress;
    double x[2], y[2];
    const double wider[] = {4, 9}, flipped[] = {-2, 1}, zero[] = {0, 0}, capped[] = {1.5, 9};

    settings.method = JKOPT_METHOD_SIMPLEX;
    OK(jkopt_control_new(&control));
    OK(jkopt_solver_new(problem, &settings, control, &solver));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL && near(info.objective, -5));
    CHECK(info.num_x == 2 && info.num_y == 2);
    OK(jkopt_solution_x(solution, x, 2));
    OK(jkopt_solution_y(solution, y, 2));
    CHECK(near(x[0], 3) && near(x[1], 1));
    CHECK(near(y[0], -0.5) && near(y[1], -0.5));
    CHECK(jkopt_solution_x(solution, x, 1) == JKOPT_CODE_INVALID_ARGUMENT);
    jkopt_solution_free(solution);

    OK(jkopt_solver_set_row_bounds(solver, NULL, wider));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(near(info.objective, -6.5));
    OK(jkopt_control_progress(control, &progress));
    CHECK(progress.iterations == info.iterations && isnan(progress.incumbent));
    jkopt_solution_free(solution);

    OK(jkopt_solver_set_objective(solver, flipped));
    OK(jkopt_control_cancel(control));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_INTERRUPTED);
    jkopt_solution_free(solution);

    OK(jkopt_control_reset(control));
    OK(jkopt_solver_set_var_bounds(solver, NULL, capped));
    OK(jkopt_solver_set_var_bounds(solver, zero, capped));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL && near(info.objective, -3));
    jkopt_solution_free(solution);
    jkopt_control_free(control);
    jkopt_solver_free(solver);
    jkopt_problem_free(problem);
}

/* minimize x^2 + y^2  subject to  x + y = 2 */
static void differentiate(void) {
    const double objective[] = {0, 0}, ones[] = {1, 1}, total[] = {2}, twos[] = {2, 2};
    const uint32_t row_ptr[] = {0, 2}, columns[] = {0, 1}, diagonal[] = {0, 1, 2};
    const double unit[] = {1, 0}, one[] = {1};
    JkoptProblem *problem = NULL, *current = NULL;
    JkoptSolver *solver = NULL;
    JkoptSolution *solution = NULL;
    JkoptSensitivity *sensitivity = NULL;
    JkoptProblemTangent change;
    JkoptProblemGradient gradient;
    double dx[2], value, costs[2], lower[1], upper[1];

    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 2, 1, objective, row_ptr, columns,
                         ones, total, total, NULL, NULL, &problem));
    OK(jkopt_problem_set_quadratic(problem, diagonal, columns, twos));
    OK(jkopt_solver_new(problem, NULL, NULL, &solver));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solver_problem(solver, &current));
    OK(jkopt_sensitivity_new(current, solution, &sensitivity));

    memset(&change, 0, sizeof change);
    change.row_lower = one;
    change.row_upper = one;
    OK(jkopt_sensitivity_jvp(sensitivity, &change, dx, NULL, &value));
    CHECK(near(dx[0], 0.5) && near(dx[1], 0.5) && near(value, 2));

    memset(&gradient, 0, sizeof gradient);
    gradient.objective = costs;
    gradient.row_lower = lower;
    gradient.row_upper = upper;
    OK(jkopt_sensitivity_vjp(sensitivity, unit, NULL, 0, &gradient));
    CHECK(near(costs[0], -0.25) && near(costs[1], 0.25));
    CHECK(near(lower[0] + upper[0], 0.5));

    /* Omitted directions must clear inputs left by the previous calls. */
    memset(&change, 0, sizeof change);
    OK(jkopt_sensitivity_jvp(sensitivity, &change, dx, NULL, &value));
    CHECK(near(dx[0], 0) && near(dx[1], 0) && near(value, 0));
    OK(jkopt_sensitivity_vjp(sensitivity, NULL, NULL, 0, &gradient));
    CHECK(near(costs[0], 0) && near(costs[1], 0));

    jkopt_sensitivity_free(sensitivity);
    jkopt_solution_free(solution);
    jkopt_solver_free(solver);
    jkopt_problem_free(current);
    jkopt_problem_free(problem);
}

/* The linear problem restricted to whole numbers. */
static void search_integers(void) {
    const size_t integers[] = {0, 1}, missing[] = {7};
    JkoptProblem *problem = linear();
    JkoptSolution *solution = NULL;
    JkoptSensitivity *sensitivity = NULL;
    JkoptSolutionInfo info;
    double x[2];

    OK(jkopt_solve_milp(problem, integers, 2, NULL, NULL, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL && near(info.objective, -5));
    CHECK(info.num_x == 2 && info.num_y == 0);
    OK(jkopt_solution_x(solution, x, 2));
    CHECK(x[0] == 3 && x[1] == 1);
    CHECK(jkopt_sensitivity_new(problem, solution, &sensitivity) ==
          JKOPT_CODE_UNSUPPORTED);
    jkopt_solution_free(solution);
    CHECK(jkopt_solve_milp(problem, missing, 1, NULL, NULL, &solution) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(solution == NULL);
    jkopt_problem_free(problem);
}

/* maximize x  subject to  |x| <= 1 */
static void solve_cone(void) {
    const double objective[] = {1}, values[] = {1}, offset[] = {1, 0};
    const uint32_t row_ptr[] = {0, 0, 1}, col_idx[] = {0};
    JkoptProblem *problem = NULL;
    JkoptSolver *solver = NULL;
    JkoptSolution *solution = NULL;
    JkoptSolutionInfo info;

    OK(jkopt_problem_new(JKOPT_SENSE_MAXIMIZE, 1, 2, objective, row_ptr, col_idx,
                         values, NULL, NULL, NULL, NULL, &problem));
    OK(jkopt_problem_add_cone(problem, 0, 2, offset));
    CHECK(jkopt_problem_add_cone(problem, 1, 2, offset) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    OK(jkopt_problem_set_offset(problem, 10));
    OK(jkopt_solver_new(problem, NULL, NULL, &solver));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL && fabs(info.objective - 11) < 1e-3);
    jkopt_solution_free(solution);
    jkopt_solver_free(solver);
    jkopt_problem_free(problem);
}

static void reject_invalid_input(void) {
    const double objective[] = {1}, lower[] = {1}, upper[] = {0};
    const uint32_t row_ptr[] = {0};
    JkoptSettings settings = jkopt_settings_default();
    JkoptProblem *problem = NULL;
    JkoptSolver *solver = NULL;

    CHECK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 1, 0, objective, row_ptr, NULL,
                            NULL, NULL, NULL, lower, upper, &problem) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(problem == NULL && strstr(jkopt_last_error(), "variable bounds"));
    CHECK(jkopt_problem_new(9, 1, 0, objective, row_ptr, NULL, NULL, NULL, NULL,
                            NULL, NULL, &problem) == JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 1, 0, NULL, row_ptr, NULL, NULL,
                            NULL, NULL, NULL, NULL, &problem) ==
          JKOPT_CODE_NULL_POINTER);
    CHECK(jkopt_solver_new(NULL, NULL, NULL, &solver) == JKOPT_CODE_NULL_POINTER);

    problem = linear();
    settings.method = 42;
    CHECK(jkopt_solver_new(problem, &settings, NULL, &solver) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    settings = jkopt_settings_default();
    settings.time_limit = -1;
    CHECK(jkopt_solver_new(problem, &settings, NULL, &solver) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    jkopt_problem_free(problem);
    jkopt_problem_free(NULL);
}

static void team_game(void) {
    const uint32_t edges[] = {0, 1, 0, 2, 1, 1, 2, 2}, exits[] = {4};
    const uint32_t runners[] = {3, 1, 4, 3, 2, 4, 3, 1, 4, 3, 2, 4};
    const size_t counts[] = {2, 2};
    uint32_t taggers[6];
    size_t n, a[1], b[2], damage[2], times[2];
    JkoptGame board = {2, {1, counts, taggers, 6}, {2, counts, runners, 12}, exits, 1, 0};
    JkoptGameSolution *s = NULL;
    JkoptGameInfo info;

    CHECK(jkopt_game_routes(edges, 4, 0, NULL, 0, 2, taggers, 1, &n) ==
          JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(n == 0);
    OK(jkopt_game_routes(edges, 4, 0, NULL, 0, 2, taggers, 2, &n));
    CHECK(n == 2 && taggers[1] == 1 && taggers[4] == 2);
    OK(jkopt_game_solve(&board, NULL, NULL, &s));
    OK(jkopt_game_info(s, &info));
    CHECK(info.rows == 2 && info.cols == 4);
    CHECK(near(info.lower, 1) && near(info.upper, 1));
    CHECK(near(info.taggers[0], 0.5) && near(info.runners[0], info.runners[3]));
    CHECK(info.payoff[0] == 2 && info.payoff[1] == 1 && info.payoff[4] == 0);
    OK(jkopt_game_sample(s, 0, 0.2, a, 1));
    OK(jkopt_game_sample(s, 1, 0.8, b, 2));
    CHECK(a[0] == 0 && b[0] < 2 && b[1] < 2);
    CHECK(jkopt_game_sample(s, 1, 0.2, b, 1) == JKOPT_CODE_INVALID_ARGUMENT);
    b[0] = 0;
    b[1] = 1;
    OK(jkopt_game_score(&board, a, b, damage, times));
    CHECK(damage[0] == 1 && damage[1] == 0 && times[0] == 2 && times[1] == 2);
    jkopt_game_free(s);
    board.runners.length--;
    CHECK(jkopt_game_solve(&board, NULL, NULL, &s) == JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(s == NULL);
    jkopt_game_free(NULL);
}

int main(void) {
    team_game();
    solve_update_and_cancel();
    differentiate();
    search_integers();
    solve_cone();
    reject_invalid_input();
    puts("C interface: ok");
    return 0;
}
