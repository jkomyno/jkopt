/* Time warm objective edits with and without progress reporting. */
#include "jkopt.h"
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "%s failed: %s\n", #expr, jkopt_last_error()); exit(1); \
} } while (0)
#define OK(expr) CHECK((expr) == JKOPT_CODE_OK)

enum { groups = 128, n = groups * 4, solves = 100 };

static uint64_t measure(const JkoptProblem *p, int trial, int watched) {
    JkoptControl *control = NULL;
    JkoptSolver *solver;
    JkoptSettings settings = jkopt_settings_default();
    settings.method = JKOPT_METHOD_SIMPLEX;
    settings.threads = 1;
    settings.tolerance = 1e-8;
    if (watched) OK(jkopt_control_new(&control));
    OK(jkopt_solver_new(p, &settings, control, &solver));

    uint64_t iterations = 0;
    clock_t start = 0;
    for (int k = 0; k <= solves; k++) {
        if (k == 1) start = clock();
        double costs[n];
        for (int j = 0; j < n; j++) costs[j] = 1 + (j + k) % 4;
        OK(jkopt_solver_set_objective(solver, costs));
        JkoptSolution *solution;
        JkoptSolutionInfo info;
        OK(jkopt_solver_solve(solver, &solution));
        OK(jkopt_solution_info(solution, &info));
        CHECK(info.status == JKOPT_STATUS_OPTIMAL);
        CHECK(fabs(info.objective - groups) < 1e-8);
        CHECK(info.primal_residual <= 1e-8 && info.dual_residual <= 1e-8);
        if (watched) {
            JkoptProgress progress;
            OK(jkopt_control_progress(control, &progress));
            CHECK(progress.iterations == info.iterations);
        }
        if (k) iterations += info.iterations;
        jkopt_solution_free(solution);
    }
    double cpu = (double)(clock() - start) / CLOCKS_PER_SEC;
    printf("%d\t%d\t%d\t%" PRIu64 "\t%.9f\n", trial, watched, solves, iterations, cpu);
    jkopt_solver_free(solver);
    if (watched) jkopt_control_free(control);
    return iterations;
}

int main(void) {
    /* Each group must pick a total of one unit from four alternatives. */
    double costs[n] = {0}, lower[n] = {0}, values[n], rhs[groups];
    uint32_t rows[groups + 1], cols[n];
    for (int j = 0; j < n; j++) {
        cols[j] = j;
        values[j] = 1;
    }
    for (int i = 0; i < groups; i++) {
        rows[i] = 4 * i;
        rhs[i] = 1;
    }
    rows[groups] = n;
    JkoptProblem *p;
    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, n, groups, costs, rows, cols,
                         values, rhs, rhs, lower, NULL, &p));
    puts("trial\tcontrol\tsolves\titerations\tcpu_s");
    for (int trial = 1; trial <= 7; trial++) {
        uint64_t a = measure(p, trial, trial % 2 == 0);
        uint64_t b = measure(p, trial, trial % 2 != 0);
        CHECK(a > 0 && a == b);
    }
    jkopt_problem_free(p);
    return 0;
}
