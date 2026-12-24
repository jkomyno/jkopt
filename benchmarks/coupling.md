# Strongly coupled nonlinear problems

[Benchmarks](README.md) · [Solver guide](nlp.md) · [Rust harness](harnesses/coupling.rs) · [Paired runs](results/coupling.tsv)

```sh
mise exec -- cargo bench --locked --bench coupling
mise exec -- cargo bench --locked --bench coupling -- --tight
```

The harness prints one TSV row per solve. All 25 generated problems have
known minimizers. Each pass requires `Converged` within three seconds,
a finite objective, and three errors at most 10⁻⁸. The errors are the
maximum row violation, KKT residual and largest absolute coordinate error.

## Results

The solver passed **25 of 25** cases in each of three paired rounds.
The baseline passed **5 of 25**, timed out on three dense square systems
and reached the 100-step limit on 17 other problems each round.

| Model family | Variables | Baseline passes per round | New passes per round |
| --- | ---: | ---: | ---: |
| Square systems | 256–1,024 | 0/3 | 3/3 |
| Nearly parallel rows with free directions | 256–1,024 | 3/3 | 3/3 |
| One-sided inequalities | 512–4,096 | 2/2 | 2/2 |
| Uneven curvature with equalities, mixed rows or bounds | 512–4,096 | 0/6 | 6/6 |
| Rotated objectives with and without bounds | 512–32,768 | 0/8 | 8/8 |
| Irregular networks | 512–32,768 | 0/3 | 3/3 |

| Median over all 75 returned points per build | Baseline | New |
| --- | ---: | ---: |
| Absolute objective error | 0.0781 | 3.43 × 10⁻¹⁸ |
| Largest coordinate error | 0.207 | 2.40 × 10⁻¹¹ |
| KKT residual | 0.863 | 4.76 × 10⁻¹⁰ |
| Elapsed time | 36.4 ms | 71.4 ms |

The target objective is zero throughout. Absolute objective error includes
infeasible points and early stops, so read it alongside the other errors.
Across the 75 new solves, the worst row violation was below 3.57 × 10⁻⁹,
the worst KKT residual below 8.77 × 10⁻⁹ and the largest coordinate error
below 8.62 × 10⁻⁹. The slowest solve took 1.71 seconds. On the five cases
that both builds solved, the median time across all three rounds fell
from 9.36 ms to 3.30 ms.

The baseline is `a1e3e61` with this harness added. Both binaries used
default features, binary64 and one CPU thread on an Apple M5 Pro.
The order alternated between rounds. Timers include callbacks and solver
setup, excluding model generation and error checks. Other repository
checks ran on the same machine. The extra derivative calls can increase
runtime, especially compared with an early stop at the step limit.

## Higher precision

The [tight run](results/coupling-tight.tsv) reduces the KKT tolerance
from 10⁻⁸ to 10⁻⁹ and the relative step tolerance from 10⁻¹⁰ to 10⁻¹².
The smaller step threshold lets the search continue when tiny changes
still improve stationarity. All 25 cases passed with the same time and
iteration budgets and a 10⁻⁹ limit on all three errors. The largest KKT
residual was below 6.51 × 10⁻¹⁰ and the largest coordinate error below
5.09 × 10⁻¹⁰. Median maximum coordinate error was 1.78 × 10⁻¹².

## What makes the problems difficult

- **Dense rows.** Each row acts on all variables through the increasing
  function t + t³/4, where t is the displacement from the target.
  In `square` and `near-rows`, neighboring row directions differ by a
  perturbation of size 10⁻⁵ before scaling. The latter uses one row per
  four variables. Row scales vary from 2⁻⁸ to 2⁸.
- **Active constraints.** The 16-row models use equalities with uneven
  curvature (`stiff`), one-sided rows (`inequalities`), or equalities,
  active inequalities and slack rows together (`mixed`). The `faces`
  variant also puts every seventh variable at a lower or upper bound.
  The objective adds signed row and bound terms to a positive quadratic.
  All those terms are nonnegative on feasible points and vanish at the target.
- **Rotated objectives.** A Walsh–Hadamard transform mixes all coordinates
  before applying quadratic and quartic costs with weights from 1 to 2¹⁸.
  The `rotated` model has free variables, `box` has an interior solution,
  and a linear term makes lower bounds active in `tilted`.
- **Irregular networks.** The `network` model penalizes coordinate errors
  and differences between errors along three directed edges per variable.
  Edge weights vary from 1 to 4,096. All costs vanish at the target.

The [extended stress tests](solver-regressions.md#smooth-nonlinear-optimization)
cover larger row sets, extreme curvature, fixed variables and objective
offsets. Add `--stress` to either command above to run them separately.

## Solver choices and limits

Above 128 variables, dense equality systems with 18 to 1,024 rows
can use two passes of modified Gram–Schmidt. This requires at least one
eighth of the Jacobian entries to be present. The solver limits the
orthogonal basis to four million entries and caps factorization work.
With fewer rows than variables it uses this projection only for a
scalar curvature approximation. It refines the step and multipliers
and checks both linear systems in their original units.

The solver can try truncated Newton steps after five accepted steps
with up to 256 dense rows. With more than 64 sparse rows, it waits
until 16 accepted steps and can reuse a band factorization across
products for a much larger active set. Without rows, it also waits
until 16 steps and retains
diagonal steps when successive coordinate estimates agree and show a
wide range of scales. Each conjugate gradient iteration estimates a Hessian product
using two extra value and derivative evaluations inside the variable box.
Each inner solve takes at most 320 iterations. A change of active rows or
bounds can require another inner solve. Expensive callbacks can dominate
runtime even with few accepted steps.

The solver projects onto the active rows with bound coordinates held
fixed. It can release a bound when the predicted gradient changes sign.
A failed projection, unusable probe or rejected trial returns control to
the usual SQP or limited-memory search. The solver checks convergence
using the original nonlinear callbacks. These synthetic cases measure
local convergence and accuracy on known solutions. They provide no
global optimality certificate or comparison with other solvers.
