# Architecture

jkopt solves linear programs with a first-order method whose iteration can run
on any device and in single or double precision, while every reported result is
measured in `f64` on the original problem.

This guide says which module owns what, how a solve flows, and where to check a
change. For why the design is this way, read the module documentation it points
to.

## The problem shape

Every part of the crate consumes one model, the bounded form in
[`src/problem.rs`](../src/problem.rs):

```text
minimize    cᵀx + c₀
subject to  row_lower ≤ A x ≤ row_upper
            var_lower ≤   x ≤ var_upper
```

An equality row has equal bounds. A one-sided row has an infinite bound. MPS
files map to it without reformulation, and so do bound changes from a
controller or a branch-and-bound tree. The model is always `f64`.

## Modules

| Module | Owns |
| --- | --- |
| [`scalar`](../src/scalar.rs) | `Real`, the sealed trait for `f32` and `f64`, and `Precision`, the run-time choice between them. |
| [`sparse`](../src/sparse.rs) | `Csr`, the one sparse format, with `u32` indices and validated invariants. |
| [`problem`](../src/problem.rs) | `Problem` and `Bounds`, with validation at construction and at every update. |
| [`mps`](../src/mps.rs) | `parse_mps`, from MPS text to a `Problem` plus names. |
| [`pdlp`](../src/pdlp/mod.rs) | `Solver`, the session. It owns the solve loop: restarts, the primal weight, termination, and the `f64` center. |
| [`pdlp::engine`](../src/pdlp/engine.rs) | The `Engine` trait and `CpuEngine`. An engine owns the scaled matrix and the iterates in its working precision. |
| [`pdlp::scaling`](../src/pdlp/scaling.rs) | Diagonal preconditioning and the maps between original and scaled units. |
| [`pdlp::kkt`](../src/pdlp/kkt.rs) | Residuals and objective values in `f64` on the original problem. |

Process I/O lives in [`src/main.rs`](../src/main.rs). Benchmark programs live
in [`benchmarks/harnesses/`](../benchmarks/harnesses) and use only the public
interface.

## How a solve flows

1. `Solver::new` scales the matrix once (geometric mean, then Ruiz, then
   Pock-Chambolle, then scalar bound and objective normalization), estimates its largest singular value to
   fix the step size, and loads the scaled matrix into an engine chosen by
   `Settings::precision`.
2. `Solver::solve` evaluates the current center in `f64`. If it is already
   optimal the solve returns without iterating.
3. Otherwise the session *recenters*: it hands the engine the problem vectors
   shifted by the center, and the engine starts a correction at zero.
4. The engine advances a batch of reflected Halpern PDHG steps and returns
   three scalars that describe how far the last step moved.
5. The session reads the candidate correction, adds it to the center in `f64`,
   and measures the result against the original problem. It then stops,
   continues, or restarts. A restart moves the center to the candidate, adapts
   the primal weight, and goes back to step 3.

Two properties follow from this split.

- **Any precision can reach tight tolerances.** The engine only ever represents
  a correction, so its rounding error scales with the correction, which shrinks
  as the solve converges. A restart is also a step of iterative refinement.
- **The engine interface is three methods.** `recenter`, `advance` and
  `read_candidate`. Warm starts and data updates never reach the engine. They
  change the center or the problem, and the next solve recenters.

## Invariants worth knowing

- A `Solution` always carries residuals computed in `f64` by
  [`kkt::evaluate`](../src/pdlp/kkt.rs), whatever engine produced the point.
- Multipliers follow the Lagrangian `cᵀx − yᵀAx`. Reduced costs are `c − Aᵀy`.
  For a minimization problem a positive multiplier marks a row at its lower
  bound. Maximization problems are solved as the negated minimization and the
  signs are restored on the way out.
- A row whose activity lies strictly inside its bounds gets a multiplier of
  exactly zero from the engine.
- The session keeps the returned point and the adapted primal weight. Solving
  again resumes, and solving after `set_objective`, `set_row_bounds` or
  `set_var_bounds` warm starts.

## What is not here yet

- Infeasible and unbounded problems are not detected. They run to a limit.
- There is no presolve.
- There is no GPU engine. The `Engine` trait is the place one plugs in.
- Quadratic objectives and cones are not modelled.

## Where to check a change

| Change | Check |
| --- | --- |
| Anything | `mise run check` |
| The iteration, restarts, scaling, or the primal weight | `cargo bench --bench netlib -- --tier 1` in both precisions and at `--tolerance 1e-8`. Solved counts and iteration counts are deterministic. Compare them before timing anything. |
| Warm starts or data updates | `cargo bench --bench mpc` |
| The MPS reader | `cargo bench --bench netlib -- --tier 2`, which parses all 91 files and compares objectives with HiGHS references. |

Benchmark inputs, conventions and recorded results are described in
[`benchmarks/README.md`](../benchmarks/README.md).
