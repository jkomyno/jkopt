/* Single-threaded CPU time for the C interface. Build as documented in embedding.md. */
#include "jkopt.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "%s failed: %s\n", #expr, jkopt_last_error()); exit(1); \
} } while (0)
#define OK(expr) CHECK((expr) == JKOPT_CODE_OK)

static void elapsed(const char *name, clock_t start, int calls) {
    printf("%s\t%d\t%.9f\n", name, calls, (double)(clock() - start) / CLOCKS_PER_SEC);
}

int main(void) {
    enum { n = 2048, calls = 50000 };
    double c[n] = {0}, a[n], shift[] = {1, 0};
    uint32_t rows[n + 1], cols[n];
    JkoptProblem *p;
    for (int i = 0; i < n; i++) {
        rows[i] = cols[i] = (uint32_t)i;
        a[i] = 1;
    }
    rows[n] = n;
    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, n, n, c, rows, cols, a,
                         NULL, NULL, NULL, NULL, &p));
    clock_t start = clock();
    for (int i = 0; i < n; i += 2)
        OK(jkopt_problem_add_cone(p, i, 2, shift));
    elapsed("add_cone", start, n / 2);
    start = clock();
    for (int i = 0; i < 500; i++)
        OK(jkopt_problem_set_offset(p, i));
    elapsed("set_offset", start, 500);
    start = clock();
    for (int i = 0; i < 128; i++)
        OK(jkopt_problem_set_quadratic(p, rows, cols, a));
    elapsed("set_quadratic", start, 128);
    jkopt_problem_free(p);

    double cost[] = {0, 0}, ones[] = {1, 1}, total[] = {2}, twos[] = {2, 2};
    uint32_t ptr[] = {0, 2};
    JkoptSolver *solver;
    JkoptSolution *solution;
    JkoptSolutionInfo info;
    OK(jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 2, 1, cost, ptr, cols,
                         ones, total, total, NULL, NULL, &p));
    OK(jkopt_problem_set_quadratic(p, rows, cols, twos));
    OK(jkopt_solver_new(p, NULL, NULL, &solver));
    OK(jkopt_solver_solve(solver, &solution));
    OK(jkopt_solution_info(solution, &info));
    CHECK(info.status == JKOPT_STATUS_OPTIMAL);
    JkoptSensitivity *s;
    OK(jkopt_sensitivity_new(p, solution, &s));
    double one[] = {1}, dx[2];
    JkoptProblemTangent change = {0};
    change.row_lower = change.row_upper = one;
    start = clock();
    for (int i = 0; i < calls; i++)
        OK(jkopt_sensitivity_jvp(s, &change, dx, NULL, NULL));
    elapsed("jvp", start, calls);
    CHECK(dx[0] > 0.499999 && dx[0] < 0.500001);
    jkopt_sensitivity_free(s);
    jkopt_solution_free(solution);
    jkopt_solver_free(solver);
    jkopt_problem_free(p);
    return 0;
}
