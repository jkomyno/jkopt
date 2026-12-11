# Architecture

jkopt solves linear, convex quadratic, and second-order cone programs. LP
iteration runs on a CPU or GPU. Quadratic and conic iteration runs on one CPU
thread, and an optional direct solver supports LPs and QPs. Every reported
residual is measured in `f64` on the original problem.

This guide says which module owns what, how a solve flows, and where to check a
change. For why the design is this way, read the module documentation it points
to.

## The problem shape

Every part of the crate consumes one model, the bounded form in
[`src/problem.rs`](../src/problem.rs):

```text
minimize    ½xᵀQx + cᵀx + c₀
subject to  row_lower ≤ A x ≤ row_upper
            var_lower ≤   x ≤ var_upper
            (A x + b)[block] ∈ K for each cone block
```

An equality row has equal bounds. A one-sided row has an infinite bound. MPS
files map to it without reformulation, and so do bound changes from a
controller or a branch-and-bound tree. QPS fills the optional symmetric
Hessian. An affine cone block uses consecutive free rows and has its own
offset. The model is always `f64`.

## Modules

| Module | Owns |
| --- | --- |
| [`scalar`](../src/scalar.rs) | `Real`, the sealed trait for `f32` and `f64`, and `Precision`, the run-time choice between them. |
| [`sparse`](../src/sparse.rs) | `Csr`, the one sparse format, with `u32` indices and validated invariants. |
| [`problem`](../src/problem.rs) | `Problem` and `Bounds`, with validation at construction and at every update. |
| [`mps`](../src/mps.rs) | `parse_mps` and `parse_qps`, from text to a `Problem` plus names. |
| [`pdlp`](../src/pdlp/mod.rs) | `Solver`, the session. It owns the solve loop: restarts, the primal weight, termination, and the `f64` center. |
| [`pdlp::engine`](../src/pdlp/engine.rs) | The `Engine` trait and `CpuEngine`. An engine owns the scaled matrix and the iterates in its working precision. |
| [`pdlp::conic`](../src/pdlp/conic.rs) | CPU Condat–Vũ steps and second-order cone projections. |
| [`pdlp::direct`](../src/pdlp/direct.rs) | Sparse LDLᵀ factorization and ADMM with cached factors. |
| [`pdlp::gpu`](../src/pdlp/gpu.rs) | `GpuEngine`, the same iteration as CubeCL kernels. Compiled only with the `wgpu` or `cuda` feature. |
| [`pdlp::scaling`](../src/pdlp/scaling.rs) | Diagonal preconditioning and the maps between original and scaled units. |
| [`pdlp::kkt`](../src/pdlp/kkt.rs) | Residuals and objective values in `f64` on the original problem. |

Process I/O lives in [`src/main.rs`](../src/main.rs). Benchmark programs live
in [`benchmarks/harnesses/`](../benchmarks/harnesses) and use only the public
interface.

## How a solve flows

1. `Solver::new` scales the matrix once (geometric mean, then Ruiz, then
   Pock-Chambolle, then scalar bound and objective normalization), estimates its largest singular value to
   fix the step size, and loads the scaled matrix into an engine chosen by
   `Settings::device` and `Settings::precision`.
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

A quadratic gradient limits the primal step and uses Halpern anchoring without
full reflection. Cone blocks use a common row scale so equilibration preserves
the cone. The dual step projects the full affine-cone multiplier before
returning a correction to the center.

`Solver::new_direct` builds a sparse quasi-definite system for ADMM. Its
factorization depends on the matrix, the Hessian, and the penalties chosen
at construction. Bounds and linear objective updates reuse the factorization.
Both methods call the same original-unit optimality check.

Two properties follow from this split.

- **Any precision can reach tight tolerances.** The engine only ever represents
  a correction, so its rounding error scales with the correction, which shrinks
  as the solve converges. A restart is also a step of iterative refinement.
- **The engine interface is three methods.** `recenter`, `advance` and
  `read_candidate`. Warm starts and data updates never reach the engine. They
  change the center or the problem, and the next solve recenters.
- **An engine waits for its device in one place.** `advance` returns a
  future, because a browser cannot block while a GPU reads back.
  `Solver::solve_async` awaits it, and `Solver::solve` runs that to completion
  on the calling thread. A CPU engine returns a future that is already
  complete.

## Devices

Both engines take the same steps. On the Netlib set they agree on the
iteration count for 71 of the 88 instances that both solve in `f32`.

**CPU.** A step is two passes, one over the variables and one over the rows,
each reading the product it needs straight from CSR. With the `threads`
feature a pool splits each pass into one contiguous block per thread. The split
is fixed, so a solve is reproducible for a given thread count, and one thread
takes exactly the steps of the build without the feature.

**GPU.** The kernels in [`pdlp::gpu`](../src/pdlp/gpu.rs) follow three rules
that the CPU engine does not need.

- *At most seven buffers per kernel.* WebGPU guarantees eight storage buffers
  per shader and CubeCL uses one for scalars. The problem vectors are
  interleaved for this, and the step that records a candidate is split in two.
- *One synchronization per batch.* Plain steps only queue work. The last step
  of a batch reduces its movement on the device and reads those sums and the
  candidate back together. Waiting for the device costs about a third of a
  millisecond on Metal and tens of milliseconds in a headless browser,
  whatever the size of the read.
- *No long rows.* A kernel gathers each row in one thread, so a step would
  take about a microsecond per nonzero of the longest row. A matrix with a row
  over 128 nonzeros is cut into segments of the square root of that length.
  One kernel forms the segment products and the step kernels add them.

Reductions on the GPU accumulate in the working precision. The session only
uses them to decide restarts. Everything it reports is recomputed in `f64` on
the host.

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
- The CUDA engine has only been compiled, never run.
- One device per solve. Nothing is partitioned across GPUs.
- The convergence check runs on the host: two `f64` matrix products per
  check, on one thread, whatever the device.
- Quadratic objectives and cones run on one CPU thread.

## Where to check a change

| Change | Check |
| --- | --- |
| Anything | `mise run check` |
| The iteration, restarts, scaling, or the primal weight | `cargo bench --bench netlib -- --tier 1` in both precisions and at `--tolerance 1e-8`. Solved counts and iteration counts are deterministic. Compare them before timing anything. |
| The GPU engine | `cargo test --features wgpu`, which compares its steps with the CPU engine, then `cargo bench --bench netlib --features wgpu -- --tier 2 --device wgpu --precision f32 --time-limit 60`. Its solved set and most iteration counts should match the CPU in `f32`. |
| Speed on a device | `cargo bench --bench assignment --features wgpu,threads -- --devices cpu,cpu:8,wgpu` |
| The browser build | `scripts/build_web.sh`, then load `examples/web/` over HTTP with `afiro.mps` next to the page. |
| Warm starts or data updates | `cargo bench --bench mpc` |
| The MPS reader | `cargo bench --bench netlib -- --tier 2`, which parses all 91 files and compares objectives with HiGHS references. |

Benchmark inputs, conventions and recorded results are described in
[`benchmarks/README.md`](../benchmarks/README.md).
