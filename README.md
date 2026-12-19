# jkopt

A solver for linear, mixed-integer linear, convex quadratic and second-order cone programs,
written in safe Rust. Every reported residual is measured in `f64` on the
original problem.

jkopt implements restarted, reflected Halpern PDHG (the method behind cuPDLPx)
on a bounded-form model, `row_lower ≤ Ax ≤ row_upper` with variable bounds.
The [CubeCL](https://github.com/tracel-ai/cubecl) kernels serve Metal,
Vulkan, DirectX 12, WebGPU and CUDA. Quadratic and conic PDHG runs on
one CPU thread or a single GPU. Grids and CPU thread pools support LPs. For LPs, sparse revised simplex can reuse
a basis after bounds or costs change. The optional `direct` feature
adds a CPU solver that reuses a sparse factorization for LPs and QPs.

For LPs, the solver propagates bounds and checks numerical certificates for
infeasibility and unboundedness. It runs on CPU, in a browser, or on one or
more NVIDIA GPUs. See [the architecture](docs/architecture.md) and
[milestones 5–22](docs/milestones.md) for implementation details and validation results.

## Table of contents

- [Use it](#use-it)
  - [Mixed-integer linear programs](#mixed-integer-linear-programs)
  - [Cancel a solve and follow its progress](#cancel-a-solve-and-follow-its-progress)
  - [Sensitivities](#sensitivities)
  - [C and C++](#c-and-c)
- [Differentiable quadratic layers](#differentiable-quadratic-layers)
  - [PyTorch](#pytorch)
- [Precision](#precision)
- [Devices](#devices)
- [Benchmarks](#benchmarks)
- [Prerequisites](#prerequisites)
- [Available commands](#available-commands)
- [Releases](#releases)
- [Coding agents](#coding-agents)
- [Contributing](#contributing)
- [License](#license)

## Use it

Solve an MPS or QPS model from the command line.

```sh
mise exec -- cargo run --release -- solve model.mps --precision f32 --tolerance 1e-6
mise exec -- cargo run --release -- solve model.mps --method simplex
mise exec -- cargo run --release --features direct -- solve model.mps
mise exec -- cargo run --release --features direct -- solve model.qps --method direct
```

The exit status is 0 when the solve is optimal, 1 when it stopped for any other
reason, and 2 on bad input.

As a library:

```rust
use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};

// minimize −x − 2y  subject to  x + y ≤ 4,  x + 3y ≤ 6,  x, y ≥ 0
let constraints = Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)])?;
let problem = Problem::minimize(
    vec![-1.0, -2.0],
    constraints,
    Bounds::new(vec![f64::NEG_INFINITY; 2], vec![4.0, 6.0])?,
    Bounds::new(vec![0.0; 2], vec![f64::INFINITY; 2])?,
)?;

let mut solver = Solver::new(&problem, Settings::default())?;
let solution = solver.solve();
assert_eq!(solution.status, Status::Optimal);
assert!((solution.objective + 5.0).abs() < 1e-3);
```

A `Solver` is a session. Update it with `set_objective`, `set_row_bounds`
or `set_var_bounds` between solves. The default `Solver::new` uses PDHG
and keeps the last point for the next solve.

If you know the family, call `Solver::new_lp`, `Solver::new_qp` or
`Solver::new_socp` with the same arguments. They check the stored Hessian
and cone blocks before setup. A zero Hessian counts as linear. On one CPU
thread in `f64`, LPs and QPs (with `direct` for QPs) use automatic method
selection. Linear-objective SOCPs can try a checked square epigraph
reduction before PDHG setup. Other configurations use PDHG. For integer
columns, use `solve_milp` or `MpsModel::solve_milp` to enforce integrality.

For automatic LP selection use `Solver::new_auto(&problem, settings)` or
`--method auto` on one CPU thread in `f64`. Unit assignment LPs can use
sparse minimum-cost matching, including fixed supplies in balance rows.
Packing LPs with one dominant resource per column can use fixed-point
iterations. The solver can also eliminate disjoint sum equalities before
calling simplex. With `--features direct`, larger LPs can try an interior
solve, including matrix-free Newton steps on wide systems. Every path
checks optimality on the original problem and shares the solve budget.
Choose simplex explicitly when the caller needs a reusable basis from
the start. To switch from PDHG or automatic selection after an LP solve,
call `solver.crossover(Settings::default())?`, then `solver.solve()`.
The second solve repairs and verifies the basis on the CPU. The
[crossover experiment](benchmarks/crossover.md) measures the entire
sequence, including setup.
See the [comparisons with HiGHS](benchmarks/README.md#automatic-lp-selection).

For LPs, `Solver::new_simplex(&problem, settings)` keeps the factored
basis across updates. Call `solver.basis()` to inspect the positions of
variables and row activities. Simplex runs on one CPU thread in `f64` and
needs no feature flag. Memory use depends on fill in the sparse factors.
See the [simplex benchmarks](benchmarks/README.md#simplex).

For an LP, `Status::Infeasible` and `Status::Unbounded` include a witness in
`solution.certificate`. Call `certificate.verify(&problem)` to check it
against the original LP. An unboundedness witness includes a feasible point
and an improving direction. A limit gives no conclusion about feasibility.
The `direct` feature adds interior point and active-set refinement to LP
solves with PDHG. It also enables Phase I recovery of infeasibility certificates.

`Problem::with_quadratic` adds a full symmetric Hessian. Use
`Problem::with_cones` and `SecondOrderCone` for affine cone constraints on
consecutive rows with free bounds. `Solver::new_direct` supports box-constrained
LPs and QPs in `f64` on one CPU thread. Its factorization survives changes to
the linear objective and row or variable bounds. For QPs with `direct`,
`Solver::new_auto` starts with the same cached steps and can try a sparse
interior solve within the remaining budget. For cones, use `Solver::new`.

### Mixed-integer linear programs

For MPS files with integer columns, choose `--method milp` to enforce
integrality or `--relax` to run a continuous method. The CLI now rejects
an implicit relaxation. Try both on the same small production model.

```sh
python3 scripts/generate_lots.py
mise exec -- cargo build --release --locked
model=.cache/benchmarks/lots/lots-8.mps
target/release/jkopt solve "$model" --relax --method simplex
target/release/jkopt solve "$model" --method milp --node-limit 100000 --time-limit 5
```

The integer optimum is 777. Use `--solution path.tsv` to save the best
feasible point by column name. The file must be new. A limited MILP
search can return an incumbent without proving optimality. The CLI
prints `first_incumbent_s` when it finds a verified integer point.
In Rust, `MilpSolution.first_incumbent_time` is an optional duration
measured from the start of the solve. See the
[first-incumbent benchmarks](benchmarks/incumbents.md) and how
[roster exchanges](benchmarks/roster.md) improve the schedule afterward.
On supported models, [integer calendar cover](benchmarks/calendar-cover.md)
can prove optimality before the first general LP solve. The
[five-roster comparison](benchmarks/roster-proofs.md) reports
solution costs, proof gaps and timings against HiGHS.
For [binary set partitioning](benchmarks/partition.md), jkopt can use
root LP prices to search for a minimum-cost exact cover. Large partitions
can also use three- and five-row cuts and branch on pairs of rows.
The [capacity benchmark](benchmarks/activation.md) shows how repeated
resource constraints can prove a mixed-integer optimum before simplex.
For [single-machine scheduling](benchmarks/schedule.md), jkopt can
bound partial job orders and verify an optimal schedule directly.
For general mixed-integer models, [sparse repair](benchmarks/milp-10.md)
can find a feasible point before the first LP finishes.
[Early bounds and fixed-charge networks](benchmarks/milp-11.md)
compares the quality of those points and their bounds against the
previous build and HiGHS.
[Root cuts and branching](benchmarks/milp-12.md) measures the effect
of recovering dual bounds from interrupted LPs, using verified child
probes and solving some precedence models before the first pivot.
[Joint row pricing](benchmarks/milp-13.md) measures early bounds and
the cost of simplex iterations on wide LPs.
[Paired integer moves](benchmarks/milp-14.md) can reduce the cost
of a feasible point before the first relaxation finishes.
[Wide root LPs and numerical recovery](benchmarks/milp-15.md)
compares time at fixed work with time to a verified proof.
[Matching and branch bounds](benchmarks/milp-16.md) shows how 17
assignments can prove the optimum of a 36,864-variable MILP.
[Automatic decomposition](benchmarks/milp-17.md) covers repeated bins
and production paths that share setup limits.
[Linked integer blocks](benchmarks/milp-18.md) measures exact
decomposition on packing problems and odd cycles with shared budgets.
[Mixed-integer block pricing](benchmarks/milp-19.md) measures bounds
and feasible solutions for binary switches with continuous loads.
[Conditional pricing bounds](benchmarks/milp-20.md) shows how jkopt
proves optimality on two MIPLIB models with one LP solve each.

In Rust, call `model.solve_milp(settings, node_limit)` on the result of
`parse_mps` to include all integer columns and conditional rows. The CLI
uses the same entry point. Fixed switches enforce or drop their rows
directly. Variable switches use outward-rounded big-M bounds and the
solver rechecks the original indicators before returning an incumbent.
`Solver` consumes the continuous problem alone. `MilpSolution.method`
identifies the algorithm. General search uses f64 CPU simplex. Integer
columns can be free or one-sided, but finite integer bounds must lie within
±2⁵³ after [domain reductions](docs/architecture.md#finite-integer-domains). The CLI
defaults to 10,000 LP nodes. `--tolerance` controls the relative gap.
Time and pivot budgets span the search. With the `threads` feature,
`--threads 4` lets [strong branching probes](docs/architecture.md#parallel-probes-and-packed-relaxations)
run concurrently. Rust callers can use `relaxation_batch` to test multiple
node boxes with a continuous CPU or GPU solver. The batch returns a single
aggregate status.

jkopt also recognizes [fixed-charge production paths](benchmarks/lots.md)
and small binary packing problems with a weighted unused-capacity
objective. These can finish with zero LP nodes. The path solver also
runs on native GPUs. Use the default f64 settings for host checks.
The kernel uses exact 32-bit integer costs.

```sh
python3 scripts/generate_lots.py
mise exec -- cargo run --locked --release --features wgpu -- solve \
  .cache/benchmarks/lots/lots-128.mps --method milp --device wgpu
```

See [algorithm details](docs/architecture.md#mixed-integer-search) and
[CPU, GPU and stability measurements](benchmarks/milp.md).

### Cancel a solve and follow its progress

Put a `Control` in `Settings::control` and keep a clone. Any thread can call
`cancel` or poll `progress`, which reports iterations and, for a mixed-integer
search, nodes, the incumbent and the global bound.

```rust
let control = Control::new();
let settings = Settings { control: Some(control.clone()), ..Settings::default() };
let search = std::thread::spawn(move || solve_milp(&problem, &integers, settings, u64::MAX));

println!("{:?}", control.progress());
control.cancel();
let best = search.join().unwrap()?; // MilpStatus::Interrupted, with the best point so far
```

A cancelled solve stops where an expired time limit would. The search checks
between simplex pivots and inside its heuristics.

### Sensitivities

With the `direct` feature, `Sensitivity` differentiates the solution of an LP
or convex QP from any method, with respect to every cost, bound and matrix
coefficient.

```rust
let solution = solver.solve();
let mut sensitivity = Sensitivity::new(solver.problem(), &solution)?;

// Forward: how does the solution move when the data changes?
let moved = sensitivity.jvp(&change)?;
// Reverse: how does one number depend on all of the data?
let gradient = sensitivity.vjp(&upstream)?;
```

The [portfolio example](examples/portfolio.rs) computes both. One factorization
serves every product. It first refines the solution on its active bounds, so a
loose solver tolerance does not limit the derivatives.

Derivatives exist only where the solution is unique and no bound is active with
a zero multiplier. Other cases return an error instead of an arbitrary number.
This is common for LPs: 5 of 87 Netlib models have a derivative as published,
and 80 have one after a small random change to their costs and bounds. A small
quadratic term makes the primal solution unique. Conic and mixed-integer
solutions are not supported.

### C and C++

The [C interface](capi/README.md) covers problems, solver sessions,
mixed-integer search, cancellation and sensitivities.

## Differentiable quadratic layers

Use `QuadraticLayer` to project a batch of predictions onto affine
constraints or fit weighted least squares with diagonal regularization.
The layer shares one sparse matrix across the batch. Each sample has
its own linear costs, targets and warm start. Variables are free.
A row with zero compliance is an equality. Positive compliance sets
the inverse weight of a squared residual.

```rust
use jkopt::{Csr, QuadraticLayer, Settings};

// Project two pairs onto x₀ + x₁ = 1. Costs are negated predictions.
let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?;
let mut layer = QuadraticLayer::new(a, vec![1., 1.], vec![0.], Settings::default())?;
let out = layer.forward(&[-2., 0., 0., -1.], &[1., 1.])?;
let grad = layer.backward(&out, &[1., 0., 0., 1.])?;
assert_eq!(grad.targets, [0.5, 0.5]);
```

The [training example](examples/train_layer.rs) fits a predictor through
this projection. `backward` takes the loss gradient on the minimizers and
returns derivatives for costs, targets and all shared coefficients. It
uses an implicit adjoint solve, so it stores no iteration history.

```sh
mise exec -- cargo run --locked --example train_layer
mise exec -- cargo run --locked --features wgpu --example train_layer -- wgpu
mise exec -- cargo run --locked --features cuda --example train_layer -- cuda
```

The CPU path uses one thread in double precision. On native GPU builds
the conjugate-gradient loop runs on one device. Host code handles
packing, refinement, final checks and gradient assembly. See the
[equations](docs/architecture.md#differentiable-quadratic-layers) and
[batch timings](benchmarks/README.md#quadratic-layer).

### Python

See the [Python API guide](docs/python.md) for the matrix/session API,
high-level `Model` builder, `JKOPT` CVXPY backend, and `diffcp`-style LP/QP
sensitivities (`solve_and_derivative`). For course setup and runnable notebooks,
see [docs/teaching.md](docs/teaching.md) and
[`examples/notebooks/`](examples/notebooks/). Academic citations are in
[CITATION.cff](CITATION.cff).

Core `jkopt` depends only on NumPy (`pip install jkopt`). Install optional
integrations with `pip install "jkopt[cvxpy]"`, `pip install "jkopt[torch]"`,
or `pip install "jkopt[scipy]"`. The default wheel enables `direct`.

### PyTorch

Start with the [research walkthrough](docs/research.md). It trains a layer
to reconcile noisy estimates with a known total, checks a gradient against
finite differences and compares accuracy on held-out samples.

Run `mise run check-python` to build the native wheel, install it with CPU
PyTorch in `.cache/pytorch`, check gradients and train the
[same predictor in Python](examples/train_layer.py). To install from this
checkout into an existing Python 3.11+ virtual environment, run
`mise exec -- python -m pip install ".[torch]"` with the environment active.

```python
import torch
from jkopt import QuadraticLayer

project = QuadraticLayer(
    row_ptr=torch.tensor([0, 2]),
    col_idx=torch.tensor([0, 1]),
    values=torch.ones(2),
    curvature=torch.ones(2),
    compliance=torch.zeros(1),
)
predictions = torch.tensor([[2., 0.], [0., 1.]], requires_grad=True)
targets = torch.ones(2, 1)
x = project(-predictions, targets)
torch.testing.assert_close(x, torch.tensor([[1.5, -0.5], [0., 1.]]))
x.square().sum().backward()
torch.testing.assert_close(predictions.grad, torch.tensor([[2., -2.], [-1., 1.]]))
```

Pass `nn.Parameter` for trainable CSR values, curvature or compliance.
The layer sums their gradients over the batch. Keep curvature positive
and compliance nonnegative. At zero compliance the derivative is one-sided.
Each forward pass keeps its own solution for backward.

On PyTorch 2.15.0, the tested version, try `torch.compile(project, fullgraph=True)` or
[compile the predictor, solve and loss together](docs/research.md#compile-a-training-objective).
Run `.cache/pytorch/bin/python examples/train_layer.py --compile` after setup.
Compiled solves rebuild their workspaces, so time both modes on your workload.

For repeated predictions with frozen coefficients, call
`fast = project.fixed()` once and then `fast(costs, targets)`. This
snapshots a small equality or soft-row problem as one dense linear map.
Only costs and targets receive gradients. It checks basis solutions at
setup and skips per-batch numerical checks. Rebuild after changing the
matrix or penalties. For wide models, `project.fixed(compact=True)`
reduces storage and supports [CUDA Graph replay](docs/research.md#when-geometry-stays-fixed).
See [fixed projection timings](benchmarks/README.md#fixed-projections).

For nonnegative allocations, upper limits and other linear inequalities,
pass a Boolean `inequalities` vector to `QuadraticLayer`. Each marked row
enforces `Aᵢ x ≤ bᵢ` and requires zero compliance. The
[allocation example](examples/allocate.py) combines a fixed total with
lower and upper bounds and differentiates the result with respect to supply
and capacity. Run it after setup with `.cache/pytorch/bin/python examples/allocate.py`.

Use strided tensors on one CPU or CUDA device, a common floating dtype
(`float32` or `float64`) and sorted, unique CSR column indices per row
(`int32` or `int64`). Both paths solve in double precision and support
first-order autograd. Eager mode also supports higher derivatives on a
stable active set. See [learning from sensitivities](docs/research.md#learn-from-sensitivities)
for an example that trains through the gradient of a solve. For higher derivatives with a captured forward, use
`torch.compile(layer, backend="eager", fullgraph=True)`. AOTAutograd
backends support first derivatives. The Rust CPU path reuses its workspace and warm
starts while coefficients stay unchanged.

With CUDA-enabled PyTorch, move the layer and inputs to the same GPU.

```python
project = project.cuda()
predictions_gpu = predictions.detach().cuda().requires_grad_()
x_gpu = project(-predictions_gpu, targets.cuda())
x_gpu.square().sum().backward()
```

The [CUDA tensor path](docs/architecture.md#pytorch-cuda-tensors) operates
directly on PyTorch storage on the current stream. Inputs, solutions and
gradients stay on the GPU. It allocates device workspaces, promotes
`float32` on device and synchronizes for scalar checks. MPS tensors and
mixed devices are rejected. See [fuzz testing](CONTRIBUTING.md#fuzz-testing)
for reproducible CPU checks.

Without inequalities, `method="auto"` uses Rust on CPU. On CUDA it reuses a dense
Cholesky factor for matrices with at most 512 rows and 1,048,576 entries
including zeros. Larger matrices use sparse iteration. Use
`method="cholesky"` to try factor reuse on CPU within those limits or
`method="sparse"` to force iteration. See the [timings against qpth and
PyTorch](benchmarks/README.md#pytorch-layers). With inequalities,
`method="auto"` runs a dense active-set algorithm on CPU or CUDA within
those same size limits. For 2–64 rows on NVIDIA GPUs with compute capability
8.0 or newer, it can use [fused Triton pivots](docs/architecture.md#fused-cuda-pivots)
automatically with Triton 3.5 or newer. Allow for compilation on first use.
See [binding constraints and gradients](docs/research.md#when-decisions-have-capacity-limits)
and the [comparison with qpth and CVXPYLayers](benchmarks/README.md#inequality-projections).

## Precision

`Settings::precision` picks the type the iteration runs in. The PDHG session holds
the current point in `f64` and asks the engine only for a correction to it, so
rounding error shrinks as the solve converges. On the Netlib set an `f32`
iteration reaches a relative tolerance of `1e-8` on as many instances as an
`f64` one. For tight cone tolerances, an `f32` solve can finish its
correction on the CPU in `f64`.

Run `mise run check-lean` for independent checks of small CPU LP, convex QP,
SOCP and MILP answers. The [Lean guide](verification/README.md) shows how to
recover a witness, prove feasibility and bound the objective error. Separate
checks measure distance to exact optima for rounded vertices and
[bound sparse row errors](verification/README.md#sparse-row-arithmetic)
from conversion, products and accumulation. Verification runs outside
the solver.

## Devices

`Settings::device` picks where the iteration runs. The default build supports
one CPU thread, including grid simulation, without external dependencies.

| Device | Feature | Notes |
| --- | --- | --- |
| `Device::Cpu` | none | One thread. |
| `Device::Cpu` with `Settings::threads` above one | `threads` | A thread pool splits each pass. |
| `Device::Wgpu` | `wgpu` | Metal, Vulkan, DirectX 12 or WebGPU. Most such devices only compute in `f32`. |
| `Device::CpuGrid { rows, cols }` | none | Simulate an LP partition on one thread. |
| `Device::Cuda` | `cuda` | First NVIDIA GPU. Tested on an H100. |
| `Device::CudaGrid { rows, cols }` | `cuda` | One GPU per tile on a single host. Multi-GPU solves require NCCL. |

```sh
mise exec -- cargo run --release --features wgpu -- solve model.mps --device wgpu --precision f32
mise exec -- cargo run --release --features threads -- solve model.mps --threads 8
mise exec -- cargo run --release -- solve model.mps --grid 2x2
mise exec -- cargo run --release --features cuda -- solve model.mps --device cuda --grid 1x2
```

Asking for a device the build or the machine does not have is an error from
`Solver::new`, not a silent fallback.

### Which device to pick

Size is measured in nonzeros of the constraint matrix, since one iteration
reads each of them twice. Measured on an Apple M1 Pro in `f32`:

| Nonzeros | Fastest | Why |
| --- | --- | --- |
| Under about 30 thousand | One CPU thread | A GPU step costs about 45 µs whatever the size, and a convergence check about 1.5 ms. One thread takes about 3 ns per nonzero. |
| 30 thousand to about 1 million | CPU threads, or the GPU against one thread | The GPU is 1.2 to 2.1 times faster than one thread here (`pilot87`, `maros-r7`, `dfl001`). A thread pool is as fast or faster. |
| About 1 million and up | The GPU | At a million nonzeros the GPU is 3.9 times faster than one thread and just ahead of eight threads (3.6 times). Its lead should grow with size; nothing larger was measured. |

Three things move these lines:

- **Iteration count.** A solve that needs few iterations is dominated by setup
  and readbacks, which favors the CPU. Warm-started control loops on small
  models belong on the CPU.
- **Precision.** Most GPUs only compute in `f32`. That still reaches `1e-8`
  on Metal. CUDA also supports `f64` on capable GPUs.
- **Hardware.** The M1 Pro GPU shares memory with the CPU. A discrete GPU
  should move the crossover down, and a browser moves it up: a readback there
  costs about 50 ms instead of a third of a millisecond.

Row length does not matter: long rows are split on the GPU.

In a browser the solver runs on WebGPU from a `wasm32` build. There a thread
cannot block, so use `Solver::new_async` and `Solver::solve_async`.
[`examples/web.rs`](examples/web.rs) is a complete page:

```sh
scripts/build_web.sh && python3 -m http.server --directory examples/web
```

Open [the single solve](http://localhost:8000/) or [the repeated solves](http://localhost:8000/bench.html).
Both pages include a small allocation QP. Use `?device=cpu` for WASM without
WebGPU or `?model=example.qps` for another file served from the same directory.
[Timings](benchmarks/README.md#repeated-solves) separate setup from updates.

## Benchmarks

`mise run bench` compares jkopt with HiGHS, Gurobi, SCIP, Clarabel, OSQP and
OR-Tools PDLP on LP, QP, SOCP and MILP suites. It records each solve as one JSON
row in `benchmarks/runs/` with its solve time, status, an independent check,
error to the known optimum, duality or MIP gap, and iterations or nodes.
`mise run bench-render` turns those rows into the tables in
[benchmarks/report](benchmarks/report/README.md). [bench/README.md](bench/README.md)
describes the profiles, the schema and the method. The record of approaches
that were tried, including those that failed, is in [docs/history](docs/history/README.md).

The [progressive stress suite](benchmarks/stress.md) covers large
Mittelmann LPs, MIPLIB relaxations and integer searches, production
planning, MPC, Maros and QPLIB. It includes raw timings, gaps, memory
limits and warm-start comparisons.

The [cross-solver report](benchmarks/pareto.md) separates verified
coverage, speed and solution quality. It also lists the
[next three priorities](benchmarks/pareto.md#next-three-priorities).

[Signed bound elimination](benchmarks/pareto.md#signed-bound-elimination)
sped up three development QPs by 1.16–1.24×. Across 138 cases,
both builds verified the same 130 in all five rounds. Median speedup
was 1.002×. Against PIQP 0.8.2, jkopt won 93 of 121 shared timings,
up from 92 in that run. PIQP retained the lower median duality gap.

The [sparse factor storage change](benchmarks/pareto.md#storage-for-repeated-sparse-factorizations)
removed two allocations and saved 22–37 KB of retained storage on
three target QPs. Timings were mixed. Both builds verified 130 of
138 cases in all five rounds. The new build beat PIQP 0.8.2 on 91 of
121 shared timings, up from 90 in the same run.

The [sparse Hessian and constraint changes](benchmarks/pareto.md#sparse-hessian-rows-and-single-variable-constraints)
improved 89 of 129 shared QP medians, with a median speedup of 1.011×.
Only three gains had disjoint timing ranges. Both builds beat PIQP
on 88 of 120 shared timings. The 129 exclude `cont-101`, where both
builds missed the half-second budget in one of five rounds.

In the [scaling and row-access comparison](benchmarks/pareto.md#scaling-and-sparse-row-access),
jkopt improved 115 of 130 verified median times with a median speedup
of 1.037×. Only 43 gains had disjoint timing ranges. Three of the
15 slower medians remained slower on retest. A separate export check
found identical solution vectors on the same 130 models.
Against PIQP 0.8.2, jkopt won 86 of 121 shared timings.
PIQP retained the lower median duality gap, 8.01e-11 against 8.30e-10.

In the preceding [five-round QP comparison](benchmarks/pareto.md#small-active-sets-and-sparse-refinement),
both jkopt builds verified the same 130 of 138 cases. The median
duality gap fell from 3.52e-9 to 8.64e-10. Median per-model speedup
was 1.003× across those 130 and 2.94× in a separate 16-model retest.
PIQP won all four larger timings in the retest.

In the earlier [three-round QP comparison](benchmarks/pareto.md#qp-accuracy)
at `1e-6` and 0.5 seconds per solve, both jkopt builds with `direct`
verified 130 of 138 Maros–Mészáros cases. Median duality gap fell
from 1.75e-8 to 3.52e-9, with 13 smaller gaps and two larger ones.
The new build was faster on 78 of 130 shared medians. On the 121
cases verified by both jkopt and PIQP 0.8.2, jkopt won 78 timings.
PIQP retained the lower median gap, 8.01e-11 against 3.97e-9.
Considering time and all three residuals together, jkopt dominated
on 26 models and PIQP on 25. Gurobi 14 verified 30 models, excluded
102 under its license and missed six others. jkopt won all 30 shared
timings. Timings include setup and Gurobi model construction.

In an earlier M1 Pro run, the automatic QP solver with `direct` passed independent
residual checks on [138 of 138 Maros–Mészáros QPs](benchmarks/README.md#full-automatic-qp-sweep)
at `1e-4` within 10 seconds per solve. The archive has one discrepant
reference objective, bounded independently with rational arithmetic.

In the earlier [one-second Netlib sweep](benchmarks/pareto.md#netlib-trials)
at `1e-8`, jkopt passed 90 of 91 LPs. Only `dfl001` timed out.
jkopt was faster on 82 of 86 shared passes against default HiGHS
and 86 of 88 against HiGHS IPM.
The LP timer includes jkopt solver construction and solve. For HiGHS
it measures `run` after model construction. Against the previous build,
jkopt gained one verified LP but won 39 medians and lost 50. Only
seven wins and three losses had nonoverlapping ranges.
Two [later checks](benchmarks/pareto.md#netlib-regression-checks)
passed 89 of 91 each, with intermittent timeouts on `maros-r7`
and `pilot87` in addition to `dfl001`.

In an earlier [three-round comparison](benchmarks/README.md#three-round-ipm-comparison),
jkopt was faster than HiGHS IPM on 74 of 88 jointly verified LPs.
The median speedup was 2.32×. HiGHS had the lower shifted geometric
mean time on that set.

With `--features direct`, PDHG and CPU refinement passed the independent
residual and reference objective checks at `1e-4` on all 91 feasible
Netlib LPs. All 29 infeasible LPs had verified certificates.

In five alternating rounds on one Apple M1 Pro CPU thread with `f64` and
10 s per LP, jkopt used 6.5% less time than default HiGHS by the median
paired SGM10 ratio. Large gains on two LPs drove the result. HiGHS was
faster on 80/91 LPs and had a smaller worst-case residual. See the
[local comparison](benchmarks/README.md#local-comparison-results) for
per-problem counts, accuracy and tuning details.

In an earlier [60-model MILP regression run](benchmarks/holdout.md#project-replay)
with ten seconds per model, jkopt returned 24 accepted proofs.
The set guided development. Seven HiGHS inputs failed to load and
one additional HiGHS bound failed the audit. On the 52 remaining
inputs, jkopt proved 18 and HiGHS proved 10. Where both reported
finite bounds, HiGHS led on 19, jkopt on nine and 19 tied. A later
[root bound comparison](benchmarks/pareto.md#mandatory-integer-costs)
improved one of those bounds. Both builds in that comparison reproduced
23 of the 24 earlier proofs at ten seconds. A [pricing
change](benchmarks/pareto.md#integer-pricing) recovered the missing
infeasible status on `neos-2626858-aoos` in a 24-case replay.

Earlier LP runs without `direct` on the M1 Pro follow. Solved means the
relative primal residual, dual residual and objective gap are all below the
tolerance.

| Tolerance | `f64`, one CPU thread, 10 s | `f32`, one CPU thread, 10 s | `f32`, GPU, 60 s |
| --- | --- | --- | --- |
| `1e-4` | 87 / 91 | 86 / 91 | 89 / 91 |
| `1e-8` | 82 / 91 | 82 / 91 | 41 / 42 on the small instances |

The GPU column has a longer limit because these problems are small for a GPU.
With the same 60 s limit one CPU thread in `f32` also solves 89, one of them a
different instance. On the 88 that both solve, the iteration counts are
identical on 71. Wall-clock numbers, inputs, and how to reproduce are in
[`benchmarks/README.md`](benchmarks/README.md).

## Prerequisites

- [Git](https://git-scm.com/downloads) to clone and version your repository.
- [mise](https://mise.jdx.dev/getting-started.html) **2026.9.2 or newer**, available on `PATH`.
- A native compiler and linker for your platform, as required by
  [Rust](https://www.rust-lang.org/tools/install).

| Platform | Native build tools |
| --- | --- |
| macOS | Xcode Command Line Tools. Run `xcode-select --install`. |
| Debian / Ubuntu | GCC and standard build tools. Run `sudo apt install build-essential`. |
| Other Linux distributions | Install the distribution's C compiler, linker, and development headers. |
| Windows | Visual Studio Build Tools with **Desktop development with C++**, including the Windows SDK. |

mise installs Rust, rustup, rustfmt, Clippy, Mr Boxington, and the pinned release
and workflow tools. The first installation needs network access. Nix is not used.

A fresh clone needs one command after cloning. `mise run setup` checks out the
benchmark corpora pinned as submodules, installs the benchmark tools and fetches
or generates the small benchmark inputs into `.cache/`. Every download is
checked against a SHA-256 in a tracked manifest. Nothing else has to be copied
from another machine.

```sh
git clone --recurse-submodules https://github.com/jkomyno/jkopt
cd jkopt
mise run setup
```

On Windows, enable Developer Mode and clone with `git -c core.symlinks=true clone <repository-url>`
to preserve the shared agent-skill links.

## Available commands

| Command | Purpose |
| --- | --- |
| `mise run check` | Run all required stable-Rust checks. |
| `mise run check-python` | Build and test the PyTorch wheel and run the training example. |
| `mise run check-release` | Validate workflows and release packaging. |
| `mise exec -- cargo run --release -- solve <FILE.mps>` | Solve a model. |
| `mise run setup` | Prepare a fresh clone: submodules, benchmark tools and inputs. |
| `mise run bench-fetch -- --large` | Also fetch MIPLIB 2017, its subsets and the stress set. |
| `mise run bench -- --profile smoke` | Compare solvers on a profile and record rows in `benchmarks/runs/`. |
| `mise run bench-render` | Render the recorded runs into [benchmarks/report](benchmarks/report/README.md). |
| `mise run bench-site` | Build and serve the benchmark page with the in-browser WebGPU run. |
| `mise run references` | Check out the reference solver sources under `references/`. |
| `python3 -I scripts/fetch_benchmarks.py --tier 2` | Download and verify the Netlib models. |
| `mise exec -- cargo bench --bench netlib -- --tier 1` | Run the Netlib benchmark. |
| `mise exec -- cargo bench --bench mpc` | Run the receding-horizon warm-start benchmark. |
| `mise exec -- cargo bench --bench assignment --features wgpu,threads -- --devices cpu,cpu:8,wgpu` | Time devices against each other on a large problem. |
| `mise exec -- cargo test --features wgpu` | Run the tests that need a GPU. |
| `mise run build-web` | Build the browser example. |
| `mise exec -- cargo doc --locked --no-deps --open` | Build and open API documentation. |

Use `mise exec -- cargo ...` in terminals, editors, and agent sessions to select
the repository's tools and Cargo wrapper. The minimum supported Rust version is
1.100.

## Releases

[release-plz](https://release-plz.dev/) opens a PR with version bumps and a
`CHANGELOG.md` generated from Conventional Commits. Use Conventional Commit PR
titles and squash merges. After a release PR merges and CI passes, release-plz
creates the version tag and dispatches the binary workflow. dist packages macOS
arm64/x64, Linux x64, and Windows x64 binaries and checksums into a GitHub Release.
Pull requests build the same platform archives as downloadable Actions artifacts.

Enable **Settings → Actions → General → Allow GitHub Actions to create and
approve pull requests** in your repository before the first merge. The workflows
use `GITHUB_TOKEN`; no personal token or crates.io credentials are needed.
`publish = false` continues to disable crates.io publication.

After the first stable release is published, install it with:

```sh
mise use -g github:jkomyno/jkopt@latest
```

The `github:` prefix allows installation without a mise registry entry.
PR artifacts can be downloaded from the **Binaries** workflow; they are separate
from GitHub Releases. Per-commit snapshot releases are not configured.

See [Contributing](CONTRIBUTING.md#release-workflow) for release checks and recovery.

## Coding agents

[`AGENTS.md`](AGENTS.md) holds repository instructions. All skill content lives
in [`.agents/skills/`](.agents/skills/).

| Agent | Instructions | Skills |
| --- | --- | --- |
| Codex | `AGENTS.md` | Discovers `.agents/skills/`. |
| Claude Code | `CLAUDE.md` imports `AGENTS.md`. | `.claude/skills/` links to canonical skill directories. |
| Pi | `AGENTS.md` | Discovers `.agents/skills/`. |

`rust-best-practices` covers ownership, API design, errors, and measured
performance. `rust-review` produces concrete, prioritized findings. Reference
digests load on demand. Edit skills only in `.agents/skills/`.

The vendored revision and license are recorded in
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the development workflow, MSRV
checks, tool updates, and pull request expectations.

## License

[MIT](LICENSE). Vendored skills retain their upstream license notices.
