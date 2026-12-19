Archived from the untracked design notes, `04-milestones.md` (2026-12-13).

# Milestones

Four deliverables. Each has a predicate that a command can check.

## Milestone 1: CPU core, both precisions, warm starts, harness

**Built.** Commits `cc802f9` through `81a6281` on `main`.

| Piece | Where |
| --- | --- |
| Bounded-form model, validated | `src/problem.rs` |
| CSR with `u32` indices | `src/sparse.rs` |
| MPS reader, free and fixed format | `src/mps.rs` |
| Session: scaling, restarts, primal weight, `f64` termination, warm starts, data updates | `src/pdlp/mod.rs` |
| Engine interface and a CPU engine generic over `f32` and `f64` | `src/pdlp/engine.rs` |
| `jkopt solve` | `src/main.rs` |
| Netlib manifest, fetcher and harness. Control-loop harness | `benchmarks/`, `scripts/` |
| 16 unit tests, 8 integration tests, 8 doc tests | `mise run check` |

Predicate, as agreed with Gemini before the results were in:

| Predicate | Target | Measured | Met |
| --- | --- | --- | --- |
| `mise run check` | green | green | yes |
| Netlib `f64`, `1e-4`, 10 s | 86 of 91 | 87 | yes |
| Netlib `f32`, `1e-4`, 10 s | 78 of 91 | 86 | yes |
| Warm control loop against cold, median iterations | at most 0.5 | 0.60 to 0.75 with a shifted start, 0.80 to 0.88 with a plain one | **no** |

Notes on the results:

- **The `f64` target was met only after round 3.** It stood at 85 until
  geometric-mean scaling was added, at Gemini's prompting.
- **The remaining failures are mostly slow, not stuck.** With a 60 s limit
  `fit2d` solves in 11 s and `pilot` in 28 s (**measured**, one run, `f64`).
  `greenbea` and `greenbeb` do not. That is 89 of 91. Before the scaling
  change the 60 s count was 90, with only `greenbea` unsolved.
- **The warm-start target was a guess**, set before any measurement. The
  saving is real and smaller. Do not chase 0.5 inside PDHG. The direct engine
  of milestone 3 is the answer for this workload.

Carried over, small:

- Assignment LP generator, the first benchmark large enough for a GPU.
- Peak-memory recording and a script that diffs two result files per
  instance.
- Treat MPS bounds of magnitude `1e20` or more as infinite, as HiGHS does.

## Milestone 2: a GPU engine through CubeCL

Scope:

- `CubeclEngine<R, T>` behind optional `wgpu` and `cuda` features: fused
  primal and dual updates, CSR SpMV, chunked reductions. Start from the
  CubeCL prototype (a session scratch project, not preserved).
- A `Device` setting that picks the engine.
- The async interface for `wasm32`, decided with a browser prototype.
- Optional CPU threads, needed for an honest comparison.

Predicate:

- Kernel tests agree with `CpuEngine<f32>` to rounding on random inputs.
- wgpu on the M1 Pro solves the same Netlib instances as the CPU `f32` engine
  at `1e-4`, give or take two.
- wgpu on Metal reaches `1e-8` in `f32` on at least 40 of the 42 small Netlib
  instances. This is the test that fast math does not break the correction
  design.
- wgpu beats the one-thread CPU engine on an assignment LP of at least 1M
  nonzeros, by paired timing. Report the multi-thread CPU time next to it.
- The check cadence is re-measured on the GPU, where a check costs a
  readback.
- `afiro` solves in headless Chromium from a `wasm32` build.
- `cargo check --features cuda` passes.

This is the milestone that delivers "LP on two backends".

## Milestone 3: QP, SOCP, and the direct engine

Scope:

- `quadratic: Option<Csr<f64>>` and cone blocks on `Problem`. PDHG support
  for both.
- A CPU direct engine on `faer` sparse LDLᵀ for the tiny and small tiers.
  Choose between OSQP-style ADMM, which reuses one factorization across a
  control loop, and an interior-point method, by prototype on the control
  benchmark.
- A QPS reader. Maros-Mészáros manifest. Quadrotor MPC and keep-out
  generators.
- QP needs a smaller reflection than LP, and cone projections may be
  inexact. See `07-operator-theory.md`.

Predicate:

- At least 80 percent of Maros-Mészáros instances under 50k nonzeros solve to
  `1e-4`.
- A 200-variable control QP solves warm in under 2 ms at p99 on the M1 Pro,
  and under 10 ms in a two-core, 2 GB arm64 container.
- A 5k-variable keep-out SOCP solves to `1e-4`.

## Milestone 4: certificates, presolve, multi-GPU, CUDA

Scope:

- Infeasibility and unboundedness detection with certificates.
- A light presolve and the active-set step boost.
- A 2D-partitioned engine across devices on one node.
- CUDA run on real hardware.
- Detection from the minimal displacement vector, and the step boost as a
  semismooth Newton step. See `07-operator-theory.md`.

Predicate:

- Every Netlib infeasible instance is reported infeasible, with no false
  positive on the feasible set.
- Netlib `f64` reaches 89 of 91 in 10 s.
- A partitioned solve matches the unpartitioned one on a CPU simulation and
  scales on two GPUs on a Mittelmann LP of at least 5M nonzeros.

## Order

Milestone 2 next. The engine interface is ready for it, and WebGPU is the
first target in the brief.

Gemini reached the same order independently, for a sharper reason: the engine
interface, the `u32` CSR and the correction design are all bets on GPU
execution, and none has run on a GPU inside the solver. Finding a flaw there
after QP, SOCP and a direct engine depend on the interface would cost more.

One argument for swapping 2 and 3 remains. The embedded control loop is the
workload where the current solver is weakest, and the direct engine is what
fixes it. If the embedded use matters more in the near term than the WebGPU
demonstration, do the direct engine first. That is a priority call for the
owner, not a technical one.

## Later, not scheduled

Simplex or crossover for tree search. MILP. SDP. Multi-node. Python
bindings. `f16`.
