# Smooth nonlinear optimization

[All benchmarks](README.md) · [Rust harness](harnesses/nlp.rs) · [Large constrained problems](#large-constrained-problems)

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

| Model | First method tried |
| --- | --- |
| Unconstrained | Limited-memory BFGS with up to 32 curvature pairs |
| Constrained, up to 128 variables | Dense damped BFGS with an active set for up to 256 rows |
| More than 128 variables, bounds only | Projected limited-memory BFGS, restarting when the active bounds change |
| More than 128 variables with rows | Sparse SQP with a spectral or diagonal Hessian |

On large models the solver checks how much each gradient component changes
per unit step. When estimates agree on at least half the coordinates and
span four orders of magnitude, the solver can use a separate scale on each
axis. The [conditioning benchmark](conditioning.md) tests both this choice
and the effect of nearly dependent rows on solution accuracy.

When variables interact strongly, a diagonal approximation may be poor.
The solver can use extra gradient evaluations to estimate how a change
in one variable affects the others. See the [coupling benchmark](coupling.md)
for the costs, limits and results on problems with active bounds and rows.

Sparse SQP can solve the linearized equalities directly. It tries an
orthogonal row basis for dense systems with up to 1,024 rows and a
pivoted factorization for sparse square systems. Both avoid squaring
the condition number.

The general projection eliminates fixed coordinates and solves for active row multipliers.
It uses a banded factorization when rows sharing a free variable are at most
16 positions apart. Wider couplings use preconditioned conjugate gradients
without forming the row product matrix. Both paths use storage linear in the
number of variables, rows and Jacobian entries. For fewer equalities than
variables, a pivoted solve can retry an unsuccessful projection. The
general QP solver handles remaining failures. Its cost depends on the
problem. Penalized slacks can recover from an infeasible linearization.

Inspect `status`, `violation` and `kkt_residual`. A `Converged` point
meets first-order conditions and can still be a saddle point or a local
maximum. Row multipliers are positive for lower bounds and negative for
upper bounds. Feasibility and stationarity are checked in the original
units, so changing units can affect the stopping test.

## Funnel acceptance

`solve_nlp` uses an L1 merit function by default. To try the
[funnel](../src/nlp/funnel.rs), call
`solve_nlp_with_globalization(model, seed, rows, vars, settings, SqpGlobalization::Funnel)`.
This changes constrained steps only. Smooth models without rows use the
same box or unconstrained solver. The [paired measurements](funnel.md)
include a curved constraint where the merit search stops at an infeasible
point and the funnel recovers feasibility.

The rule follows [Kiessling, Leyffer and Vanaret, Algorithm 2](https://optimization-online.org/wp-content/uploads/2024/09/A-Unified-Funnel-Restoration-SQP-Algorithm.pdf#page=9).
For a box-projected point let $h$ be the sum of distances of all row
values to their intervals. The initial width is $\tau=\max(100,1.25h)$.
Every trial must stay inside the width. Compute the predicted objective
decrease $D=-\nabla f^\top d-d^\top B d/2$ once for the full direction.

* If $D\ge0.999h^2$, require an objective decrease of at least
  $10^{-4}\alpha D$ and keep the width unchanged.
* Otherwise require $h_{trial}\le0.99\tau$ and replace the width by
  $(h_{trial}+\tau)/2$ on acceptance.

Backtracking halves $\alpha$ while retaining the original test. A
second-order correction or a shooting reset must pass the same test.
Trust-region steps use $\alpha=1$ and shrink the box on rejection.

If the quadratic subproblem is infeasible, restoration minimizes the
**linearized** L1 violation plus $\|d\|^2/2$. The same recovery is
available after search exhaustion with a violated row. Restoration
requires a decrease in actual L1 violation of at least $10^{-4}\alpha$
times the predicted reduction in violation. It freezes the curvature
model and discards slack prices. The original subproblem must become
feasible again and $h$ must fall to $0.99\min(\tau,h_{entry})$ or
below before resuming the objective search. On return the width narrows
as for a feasibility step.

Both phases share time, cancellation and accepted-step limits. Only the
original KKT check can report convergence. The reported `violation` is
still the **maximum** row distance. Failure of a local linearization
cannot prove infeasibility of the nonlinear problem.

## Large constrained problems

Run the five models at 256, 1,024 and 70,000 variables with `--large`.
The separate million-variable run needs several GiB of free memory.

```sh
mise exec -- cargo bench --locked --bench nlp -- --large
mise exec -- cargo bench --locked --bench nlp -- --million
```

Each model has a known solution. Both the sine chain and the cyclic network
target zero. The network couples each variable to two others at offsets 1 and
71. Its sine coefficients sum to 0.8, so any feasible point must satisfy
‖x‖∞ ≤ 0.8 ‖x‖∞. The disk, shared budget and bounded Rosenbrock models
repeat the target pairs (1, 0), (0, 2) and (0.8, 0.64), respectively.
The budget fixes the sum of all variables to the variable count.

The [three paired rounds](results/nlp-large.tsv) compare `960c802` with
the sparse solver in `9392fa7` using the same Rust harness, default features and one
Apple M5 Pro CPU thread. The order of the builds alternates between rounds.
Both use binary64, 100 accepted steps and a per-solve budget of two seconds
for `--large` or 15 seconds for `--million`. A pass requires `Converged`
within budget, with row violation, KKT residual and maximum coordinate
error each at most 10⁻⁸.

The baseline passed 4 of 20 cases per round. Six ran out of time, and
the dense Hessian size check rejected all ten cases at 70,000 variables
and above. The sparse solver passed all 20 cases in every round.

| Model | Median at 70,000 | Median at 1,000,000 | Worst KKT at 1,000,000 |
| --- | ---: | ---: | ---: |
| Cyclic network | 239 ms | 3.52 s | 1.86 × 10⁻⁹ |
| Sine chain | 80.1 ms | 1.38 s | 2.40 × 10⁻¹⁴ |
| Unit disks | 16.4 ms | 256 ms | 1.23 × 10⁻⁹ |
| Shared budget | 3.33 ms | 53.8 ms | 0 |
| Bounded Rosenbrock | 53.1 ms | 797 ms | 2.23 × 10⁻¹⁴ |

Across all 60 new solves, the maximum coordinate error was below
3.31 × 10⁻¹⁰. Timings include callbacks. KKT values round up.
The largest peak resident set was 116 MiB for `--large` and 2.22 GiB for
`--million`. The TSV repeats the process peak from macOS `/usr/bin/time -l`
for each model in that invocation. These structured examples have sparse
Jacobians or simple bounds. Dense or ill-conditioned models can cost more.

## Original twelve cases

Across [five paired rounds](results/nlp.tsv), the previous implementation
passed 5 of 12 cases per round and `749a8bd` passed 12 of 12.
Each pass required `Converged`, a reported KKT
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
surrounding solver changes. The new build used the solver in `749a8bd`.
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
