Archived from the untracked design notes, `01-architecture.md` (2026-12-11).

# Architecture: verdict and refinements

## Verdict on the sketch

The sketch is sound in its main bet. First-order methods are the right
starting point for a solver that must run on WebGPU, CUDA and CPU and later
partition across devices. Seven refinements follow. Each changed a decision.

### 1. The tiny tier needs a different algorithm, not a different backend

- **Measured.** The receding-horizon LP with 186 variables and 570 nonzeros
  takes a median of 2,334 PDHG iterations cold and 1,747 with a shifted warm
  start, 4.2 ms and 3.1 ms on one M1 Pro core. At 906 variables the median is
  15 ms cold and the 95th percentile 40 ms. See `benchmarks/README.md`.
- **Guess.** A direct method solves problems of this size in tens of
  iterations on a cached factorization, and a small ARM core is several times
  slower than an M1 core. No direct solver has been timed here.
- **Inferred** from the literature review (cuPDLPx, cuOpt, HPR-LP papers; the
  downloaded copies are not preserved). GPU first-order methods lose to CPU solvers
  below roughly 100k nonzeros.
- **Decision.** The tiny and small tiers get a CPU direct engine in milestone
  3: ADMM or an interior-point method on a cached sparse LDLᵀ from `faer`.
  Clarabel.rs is the reference for the interior-point route and OSQP-style
  ADMM for the route that reuses one factorization across a control loop.
  A <10 ms loop on ARM is a direct-method target until a measurement on ARM
  says otherwise.

### 2. Metal is reached through wgpu. MLX is not a backend

- **Measured** by a prototype (a session scratch project, not preserved). CubeCL kernels run
  on wgpu over Metal in `f32` with `#![forbid(unsafe_code)]` in the calling
  crate.
- **Inferred** from `references/mlx-rs`. MLX has no sparse operations, needs
  CMake and a C++ toolchain, and runs `f64` on the CPU only.
- **Decision.** Drop MLX from the target list. Apple Silicon is served by
  wgpu.

### 3. No GPU f64 is needed

WebGPU has no `f64`. Metal has none either. The sketch proposed mixed
precision in the cuOpt style, an `f32` matrix with `f64` vectors, which those
devices cannot run.

- **Decision.** The host keeps the point in `f64`. The engine iterates on a
  correction that starts at zero, against problem vectors shifted by the
  center. Each restart moves the center, which makes a restart a step of
  iterative refinement at no extra cost: the products `Ax` and `Aᵀy` it needs
  are the ones the convergence check already computed.
- **Measured.** Before this change `f32` solved 65 of 91 Netlib instances at
  `1e-4` and 11 of 42 small ones at `1e-8`. After it, 85 of 91 at `1e-4` and
  80 of 91 at `1e-8`, against 85 and 79 for `f64`. With geometric-mean
  scaling added later, 86 and 82 against 87 and 82. The mean iteration counts
  of the two precisions differ by under 1 percent, and 83 of the 86 instances
  both solve are within 10 percent of each other.
- **Not yet validated on a GPU.** wgpu enables fast math on Metal. The design
  relies on an exact comparison in the dual step and on IEEE rounding of the
  correction. Milestone 2 must rerun the `1e-8` Netlib test on Metal.
- **Inferred.** No published PDLP variant pairs iterative refinement with
  restarts this way. The literature search found none. Treat that as a search
  result and not a novelty claim.

### 4. The engine interface must be coarse

- **Measured** by the prototype. One wgpu readback costs at least 0.24 ms.
  A per-iteration host round trip would dominate small solves.
- **Decision.** An engine advances a batch of steps and returns three scalars.
  The host reads the candidate point once per check.

```rust
trait Engine {
    fn recenter(&mut self, problem: &Centered<'_>);
    fn advance(&mut self, steps: Steps, iterations: u32) -> Movement;
    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]);
}
```

- **Open.** On wasm, device creation and readback are asynchronous. The trait
  is synchronous today. Milestone 2 decides between an async twin of
  `Solver::solve` and a polling `step` method. Decide it with a browser
  prototype and not on paper.

### 5. Branch and bound cannot stand on PDLP alone

- **Inferred** from `references/HiGHS` and the cuOpt and batched-MIP papers.
  Node relaxations are small, warm started from a parent basis, and need
  vertex solutions, duals, and Farkas rays. Dual simplex does that. PDLP is
  useful at the root, in primal heuristics, and for batched strong branching
  on a GPU.
- **Decision.** The MILP path needs either a simplex engine or crossover.
  Neither is in the first four milestones. What the session already gives a
  future tree search: bound changes without rebuilding, warm starts, duals.
  What it lacks: infeasibility certificates, adding and deleting rows, and
  vertex solutions.

### 6. Infeasibility detection and presolve come before the bigger suites

A solver that runs to its time limit on an infeasible model cannot be
benchmarked on Mittelmann or MIPLIB relaxations. cuPDLPx ships both
(`references/cuPDLPx`, PSLP presolve). They are milestone 4, and they gate
suites L5 and L6 in `03-benchmarks.md`.

### 7. On the CPU, threads before SIMD

- **Measured** by the prototype. Sparse matrix-vector products over 1M
  nonzeros take 1.5 ms on one thread and 0.33 ms on eight. At 10M nonzeros
  the M1 GPU is 2.7 times slower than eight CPU threads.
- **Inferred.** SpMV is bound by memory traffic and indirect loads. Explicit
  SIMD has little to offer on CSR without a format change.
- **Decision.** Add threads behind an optional feature when a benchmark needs
  them. Do not write SIMD kernels until a profile points at one.

## Layers

```text
Problem (f64, bounded form)            src/problem.rs, src/mps.rs
   │
Solver: the session (host, f64)        src/pdlp/mod.rs
   │  scaling, step size, restarts, primal weight,
   │  termination on the original problem, the f64 center
   │
Engine (device, f32 or f64)            src/pdlp/engine.rs
   │  scaled matrix, shifted vectors, correction iterates
   │
CpuEngine<T> today. CubeclEngine<R, T> next (wgpu, cuda).
```

The public `Solver` is not generic. It holds a `Box<dyn Engine>` chosen from
`Settings`. Precision is a run-time value. Generics stay inside engines.

## How the model grows

- **Convex QP.** Add `quadratic: Option<Csr<f64>>` to `Problem`. The primal
  step gains a `Qx` term. The step-size bound changes.
- **Cones.** Keep rows in bounded form and add an optional list of cone blocks
  over row ranges. Bounds already express the zero and nonnegative cones, so
  LPs pay nothing. A second-order cone block replaces the clamp in the dual
  step by a cone projection.
- **SDP.** Each projection is an eigendecomposition. It does not fit the
  SpMV-plus-elementwise kernel set. Defer it until the conic path is proven.

## How it partitions

The engine interface already hides how many devices sit behind it, because
`advance` returns scalars and `read_candidate` returns host vectors.

- **Single node, several GPUs.** Split `A` by row blocks and `Aᵀ` by column
  blocks, as D-PDLP does (`references/D-PDLP`). Each device owns its slice of
  `x` and `y`. Halo exchange happens per step. Reductions sum per-device
  partials.
- **Several nodes, later.** The same partition with a transport underneath.
  Nothing above the engine changes.
- **Known cost.** The host `f64` check does two host SpMVs per check. On
  large problems that will dominate. The planned fix is a residual estimate
  computed on the device, with the host verifying only when the estimate says
  the solve is done.

## The kernel stack for ML experiments

The solver needs four kernels: fused elementwise updates, CSR SpMV, and
chunked dot and sum reductions. Keep them in a module that knows nothing
about `Problem` or `Solver`. Dense matmul and attention kernels already exist
in `references/cubek`. Depending on CubeCL keeps that door open. Nothing
else should be built for it now.
