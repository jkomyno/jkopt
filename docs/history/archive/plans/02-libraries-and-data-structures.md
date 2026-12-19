Archived from the untracked design notes, `02-libraries-and-data-structures.md` (2026-12-11).

# Libraries and data structures

## Build on

| Crate | Version | Role | When | Why |
| --- | --- | --- | --- | --- |
| `cubecl` | `=0.11.4`, features `wgpu`, `cuda`, both optional | GPU kernels | Milestone 2 | One Rust kernel source for WebGPU, Metal, Vulkan and CUDA. **Measured**: `#[cube(launch)]` kernels run on wgpu over Metal; `cargo check --features cuda` passes on macOS; `wasm32` check passes. Pin exactly, the interface still moves between releases. |
| `faer` | `0.24.4` | Sparse LDLᵀ and dense factorizations for the direct engine | Milestone 3 | Pure Rust, no BLAS, supports `f32` and `f64`. |
| `rayon` | current | CPU threads for SpMV | When a benchmark needs it | **Measured**: 4.5 times faster SpMV on eight threads at 1M nonzeros. Optional feature. |
| `clarabel`, `microlp` | current | Test oracles, dev-dependencies only | When QP and conic tests arrive | Independent answers to compare against. Today the Netlib manifest carries HiGHS reference objectives instead. |

The crate has **zero dependencies today**. Each one above arrives with the
milestone that needs it.

## Do not build on

| Option | Why not |
| --- | --- |
| `mlx-rs` | No sparse operations, CMake and C++ build, `f64` only on CPU (**inferred** from `references/mlx-rs`). wgpu covers Metal. |
| `cubecl-cpu` as the CPU path | Pulls a 219 MB LLVM download (**measured** by the prototype). The CPU engine is about 220 lines of safe Rust. |
| `wgpu` directly | CubeCL already wraps it. Go direct only if CubeCL blocks something. See the fallback in `05-risks.md`. |
| `sprs`, `nalgebra-sparse` | The format must match the device buffers exactly: `u32` indices, castable values. `src/sparse.rs` is small and validated. |
| BLAS, LAPACK, SuiteSparse | C and Fortran toolchains break the wasm and embedded story. |
| cuSPARSE, cuDSS | Not now. Keep them possible behind the `cuda` engine if CubeCL SpMV trails by a wide margin on real hardware. |

## Data structures

**Sparse matrix.** `Csr<T>` with `u32` row pointers and column indices. The
engine holds both `A` and `Aᵀ` in CSR. Both products are then row gathers:
no scatter, no atomics, the same kernel twice. This doubles matrix memory and
is what cuPDLPx does.

- **Guess, from Gemini's review.** Rows longer than about 512 nonzeros should
  be split across threads on a GPU. Measure on `fit2d`-like shapes before
  adding it.
- ELL or sliced-ELL formats only if a profile shows CSR SpMV is the limit.

**Problem.** Always `f64`. Bounded rows and bounded variables. Validated at
construction and at every update, so the solver never checks dimensions.

**Engine state.** Seven vectors of length `n` and five of length `m` in the
working precision, plus the two matrices. In `f32` that is about
`16·nnz + 4·(7n + 5m)` bytes. A 1M-nonzero LP fits in roughly 20 MB.

**Session state.** The center, the last products `Ax` and `Aᵀy`, and the
original problem, all `f64` on the host.

## Precision

- A sealed trait `Real` implemented for `f32` and `f64`. Engines are generic
  over it. Nothing public is.
- `Precision` is a run-time enum in `Settings`. One binary serves both.
- No `f64` kernels are required on any GPU. See refinement 3 in
  `01-architecture.md`.
- **f16: do not pursue for the solver.** The correction trick fixes rounding
  in vectors. It cannot fix a matrix stored with three significant digits,
  which bounds how much each refinement pass contracts (**inferred**, not
  measured).
- **int4, int8.** Out of scope for the solver.
- The cuOpt mixed mode, `f32` matrix with `f64` vectors, may still pay on
  CUDA for memory bandwidth. Revisit with CUDA hardware.

## Device and memory management

Owned by the engine and invisible above it. The matrix is uploaded once in
`Solver::new`. A recentering uploads six vectors. A check downloads `n + m`
values. Nothing else crosses the bus.
