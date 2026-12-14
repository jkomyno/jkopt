# C interface

`jkopt.h` exposes problems, warm-started solver sessions, mixed-integer search,
cancellation, progress and derivatives to C, C++ and any language with a C
foreign function interface.

```sh
mise exec -- cargo build --release -p jkopt-capi
cc app.c -Icapi/include -Ltarget/release -ljkopt_c -lm
```

The build produces a shared and a static library called `jkopt_c`. Make the
shared library visible to the loader at run time, for example through an rpath.
To link the static one on Linux, also pass `-lpthread -ldl`.

```c
#include <math.h>
#include <stdio.h>
#include "jkopt.h"

/* minimize -x - 2y  subject to  x + y <= 4,  x + 3y <= 6,  x, y >= 0 */
int main(void) {
    double cost[] = {-1, -2}, a[] = {1, 1, 1, 3}, limit[] = {4, 6}, zero[] = {0, 0};
    uint32_t start[] = {0, 2, 4}, column[] = {0, 1, 0, 1};
    JkoptProblem *problem = NULL;
    JkoptSolver *solver = NULL;
    JkoptSolution *solution = NULL;
    JkoptSolutionInfo info;

    if (jkopt_problem_new(JKOPT_SENSE_MINIMIZE, 2, 2, cost, start, column, a,
                          NULL, limit, zero, NULL, &problem) ||
        jkopt_solver_new(problem, NULL, NULL, &solver) ||
        jkopt_solver_solve(solver, &solution) ||
        jkopt_solution_info(solution, &info)) {
        fprintf(stderr, "%s\n", jkopt_last_error());
    } else {
        printf("status %d, objective %g\n", info.status, info.objective);
    }
    jkopt_solution_free(solution);
    jkopt_solver_free(solver);
    jkopt_problem_free(problem);
}
```

- A solve that hits a limit still returns `JKOPT_CODE_OK`. Read the reason from
  `info.status`.
- To stop a solve from another thread, pass a `JkoptControl` and call
  `jkopt_control_cancel`. `jkopt_control_progress` reads its state meanwhile.
- A Rust panic becomes `JKOPT_CODE_PANIC` and disables the handle in use. It
  never unwinds into C.
- The interface runs on the CPU. It can change between 0.x releases, so compile
  against the header of the library you link.

`tests/smoke.c` covers every function. After changing `src/lib.rs`, run
`mise run c-header` and `mise run check-c`.
