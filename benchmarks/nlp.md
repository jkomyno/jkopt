# Smooth nonlinear optimization

[All benchmarks](README.md) · [Rust harness](harnesses/nlp.rs) · [Five paired rounds](results/nlp.tsv)

Run from the repository root. No datasets, GPU or optional features are required.

```sh
mise exec -- cargo bench --locked --bench nlp
```

## Choosing a model

Implement [`Nlp`](../src/nlp.rs) in Rust. Supply an objective and row values
in `values`, then the objective gradient and sparse Jacobian triplets in
`derivatives`. Pass the initial point, row bounds, variable bounds and
`SqpSettings` to `solve_nlp`. The [integration tests](../tests/nlp.rs)
include a pendulum controller, product constraints and cancellation.

* With zero rows and all variables free, the solver uses limited-memory
  BFGS with up to 32 curvature pairs. The line search seeks sufficient
  decrease and the strong Wolfe curvature condition. If the search runs
  out of trials, it can keep a step with sufficient decrease.
* For constrained problems, sequential quadratic programming uses a dense
  Hessian approximation. Storage grows quadratically with variable count.
  Up to 128 variables and 256 rows, the solver first tries an active set.
  Larger or dependent systems use the general QP solver. Penalized slacks
  can recover from an infeasible linearization.

Inspect `status`, `violation` and `kkt_residual`. A `Converged` point
meets first-order conditions and can still be a saddle point or a local
maximum. Row multipliers are positive for lower bounds and negative for
upper bounds. Feasibility and stationarity are checked in the original
units, so changing units can affect the stopping test.

## Measured results

The previous implementation passed 5 of 12 cases in each round. The new
one passed 12 of 12. Each pass required `Converged`, a reported KKT
residual at most 10⁻⁸ and maximum coordinate error at most 10⁻⁸ against
the known solution. Across all 60 new solves, the worst reported residual
was 1.44 × 10⁻⁹ or less and the largest coordinate error was below 4 × 10⁻¹⁰.

On the five cases both builds solved, the median speedup was **19.7×**.
For each case, divide the previous median time by the new median time.
The speedup excludes all seven cases where the previous solver stopped early.

| Case | Variables | Previous median or stop | New median | New steps |
| --- | ---: | ---: | ---: | ---: |
| Rosenbrock | 2 | 1,427 µs | 37 µs | 33 |
| Repeated Rosenbrock | 32 | Step limit | 46 µs | 33 |
| Repeated Rosenbrock | 256 | Time limit | 233 µs | 33 |
| Box-constrained Rosenbrock | 2 | QP failed | 20 µs | 28 |
| Unit circle | 2 | 162 µs | 13 µs | 8 |
| Circle scaled by 10⁻⁵ | 2 | QP failed | 9 µs | 8 |
| Circle scaled by 10⁵ | 2 | QP failed | 8 µs | 8 |
| Unit disk | 2 | 113 µs | 6 µs | 7 |
| Circle with an extra objective term | 2 | Step limit | 10 µs | 6 |
| Rosenbrock with varied starts | 16 | Step limit | 109 µs | 97 |
| Sine chain | 12 | 1,141 µs | 61 µs | 7 |
| Sine chain | 48 | 33,734 µs | 926 µs | 9 |

Both builds used the same harness on an Apple M5 Pro, one CPU thread,
binary64, default Cargo features, 100 accepted steps and two seconds
per solve. The baseline used `src/nlp.rs` from `d8674be` with the same
surrounding solver changes. The new build used the working tree.
Each round ran both binaries, alternating which ran first. Timers include
the solver and its callbacks. These rounds ran after the Rust checks finished.

The three circle scales have the same feasible set. The extra objective
term is 100 times the equality residual, so it vanishes on the circle but
can cause rejection of a good tangent step. The repeated valleys share
a starting point in every pair. The varied case gives each pair a different
start. These small development cases measure specific behavior. They do
not establish a general speedup or a global optimality guarantee.

## Scaling and curvature regression

The [rotation test](../tests/nlp.rs) varies the objective direction, start
and constraint scale from 10⁻⁵ through 10⁵. Each of 100 directions is tested
on a disk, a circle and a circle with the extra objective term.
The [recorded runs](results/nlp-rotations.tsv) used the same two builds,
100 steps and no time limit.

| Model | Previous converged | New converged |
| --- | ---: | ---: |
| Disk | 64/100 | 100/100 |
| Circle | 63/100 | 100/100 |
| Circle with extra objective term | 0/100 | 100/100 |

All 300 new runs met the 10⁻⁸ KKT tolerance. The largest coordinate error
was 1.014 × 10⁻⁸, with two results just above 10⁻⁸. The test allows
2 × 10⁻⁸ for coordinate and scaled multiplier errors. For scale `s` and
extra cost coefficient `c`, it compares `s * y` against `c - 0.5`.

```sh
mise exec -- cargo test --locked --release --test nlp rotated_circles_and_disks
```
