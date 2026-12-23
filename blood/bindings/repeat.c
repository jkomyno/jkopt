/* Exercise all of the release smoke scenarios with one Blood runtime. */
#define main jkopt_once
#include "../../capi/tests/smoke.c"
#undef main

extern void blood_thread_leave(void);
extern int32_t blood_cdylib_last_trap(void);

extern uint64_t jkopt_direct_factorizations(const JkoptSolver *);

extern uint64_t jkopt_simplex_reuses(const JkoptSolver *);

static void resume_simplex(void) {
    JkoptProblem *p = linear();
    JkoptSolver *solver = NULL;
    JkoptSolution *sol = NULL;
    JkoptSolutionInfo info;
    JkoptSettings settings = jkopt_settings_default();
    const double upper[] = {4, 9};
    settings.method = JKOPT_METHOD_SIMPLEX;
    settings.iteration_limit = 1;
    OK(jkopt_solver_new(p, &settings, NULL, &solver));
    jkopt_problem_free(p);
    OK(jkopt_solver_solve(solver, &sol));
    OK(jkopt_solution_info(sol, &info));
    CHECK(info.status == JKOPT_STATUS_ITERATION_LIMIT);
    jkopt_solution_free(sol);
    OK(jkopt_solver_solve(solver, &sol));
    OK(jkopt_solution_info(sol, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL && near(info.objective, -5));
    CHECK(jkopt_simplex_reuses(solver) == 1);
    jkopt_solution_free(sol);
    OK(jkopt_solver_set_row_bounds(solver, NULL, upper));
    OK(jkopt_solver_solve(solver, &sol));
    OK(jkopt_solution_info(sol, &info));
    CHECK(info.iterations == 0 && near(info.objective, -6.5));
    CHECK(jkopt_simplex_reuses(solver) == 2);
    jkopt_solution_free(sol);
    jkopt_solver_free(solver);
}

static void resume_direct(void) {
    const double objective[] = {-4}, value[] = {1}, q[] = {2}, wrong[] = {-2};
    const double upper[] = {4}, fixed[] = {1}, revised[] = {1.5};
    const uint32_t rows[] = {0, 1}, cols[] = {0};
    JkoptProblem *p = NULL;
    JkoptSolver *solver = NULL;
    JkoptSolution *a = NULL, *b = NULL;
    JkoptSolutionInfo info;
    JkoptSettings settings = jkopt_settings_default();
    double x[1], y[1];
    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 1, 1, objective, rows, cols,
                         value, NULL, upper, NULL, NULL, &p));
    OK(jkopt_problem_set_quadratic(p, rows, cols, q));
    CHECK(jkopt_problem_set_quadratic(p, rows, cols, wrong) == JKOPT_CODE_INVALID_ARGUMENT);
    settings.method = JKOPT_METHOD_DIRECT;
    settings.time_limit = 1e30;
    CHECK(jkopt_solver_new(p, &settings, NULL, &solver) == JKOPT_CODE_INVALID_ARGUMENT);
    CHECK(solver == NULL);
    settings.time_limit = INFINITY;
    settings.iteration_limit = 1;
    OK(jkopt_solver_new(p, &settings, NULL, &solver));
    jkopt_problem_free(p);
    OK(jkopt_solver_solve(solver, &a));
    OK(jkopt_solution_info(a, &info));
    CHECK(info.status == JKOPT_STATUS_ITERATION_LIMIT);
    OK(jkopt_solver_solve(solver, &b));
    OK(jkopt_solution_x(a, x, 1));
    OK(jkopt_solution_x(b, y, 1));
    CHECK(fabs(y[0] - 2) < fabs(x[0] - 2));
    CHECK(jkopt_direct_factorizations(solver) == 1);
    jkopt_solution_free(a);
    jkopt_solution_free(b);
    OK(jkopt_solver_set_row_bounds(solver, fixed, fixed));
    OK(jkopt_solver_solve(solver, &a));
    CHECK(jkopt_direct_factorizations(solver) == 2);
    OK(jkopt_solver_set_row_bounds(solver, revised, revised));
    OK(jkopt_solver_solve(solver, &b));
    CHECK(jkopt_direct_factorizations(solver) == 2);
    jkopt_solver_free(solver);
    jkopt_solution_free(a);
    jkopt_solution_free(b);
}

int main(void) {
    for (unsigned repeat = 0; repeat < 200; ++repeat) {
        solve_update_and_cancel();
        differentiate();
        resume_direct();
        resume_simplex();
        search_integers();
        solve_cone();
        reject_invalid_input();
        CHECK(blood_cdylib_last_trap() == 0);
    }
    blood_thread_leave();
    return 0;
}
