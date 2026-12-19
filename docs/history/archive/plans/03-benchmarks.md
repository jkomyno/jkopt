Archived from the untracked design notes, `03-benchmarks.md` (2026-12-11).

# Benchmark suite and harness

## The ladder

Each level is gated by a capability. Do not start a level before the one
below it is recorded.

| Level | Suite | Size | Needs | Status |
| --- | --- | --- | --- | --- |
| L0 | Netlib tier 0, 10 tiny LPs | 83 to 13k nonzeros | LP | Done. Suitable as a smoke test. |
| L1 | Netlib, all 91 feasible LPs | up to 145k nonzeros | LP | Done. 87 of 91 at `1e-4`. |
| L2 | Synthetic LPs: receding-horizon control, assignment, planted random | 200 to 10M nonzeros | LP, warm starts | Control LP done. Assignment generator not written. Planted LPs live in `tests/solver.rs`. |
| L3 | Maros-Mészáros, 138 convex QPs, smallest first | filter at 50k nonzeros first | QP, QPS reader | Not started. |
| L4 | Synthetic conic: quadrotor MPC QP, keep-out SOCP, SCP evasion sequences | tiny to medium tiers | QP, SOCP, direct engine | Not started. |
| L5 | Mittelmann LP feasibility sets | 100k to 100M nonzeros | Presolve, infeasibility detection, threads or GPU | Instance lists were kept in a session scratchpad and are not preserved. |
| L6 | MIPLIB 2017 root relaxations, "easy" set, low nonzero count first | filtered from the collection CSV | Same as L5 | The collection CSV was not preserved. |
| L7 | MIPLIB 2017 as MILP | | Tree search | Far. |

The synthetic families are the ones that matter for the embedded goal. Each
should be a generator with a seed and a size parameter, so one family covers
every tier:

- **Receding-horizon control.** A sequence of problems where only the initial
  state changes. Exists as an ℓ1 LP in `benchmarks/harnesses/mpc.rs`. Add a
  QP version with the same dynamics in milestone 3.
- **Assignment.** `k` interceptors to `k` targets with a random cost matrix.
  `2k` rows, `k²` variables, `2k²` nonzeros. The LP relaxation is integral,
  so the objective can be verified with the Hungarian method. `k = 1000`
  gives 2M nonzeros, which makes it the first GPU benchmark.
- **Keep-out SOCP.** A trajectory with linearized or second-order keep-out
  constraints.
- **SCP evasion.** A fixed sequence of convexified subproblems recorded from
  a reference run. Measures warm starts when the matrix changes too.

## Harness structure

Already in place and to be kept:

- A manifest per suite (`benchmarks/netlib.tsv`) with name, tier, size,
  reference objective and SHA-256.
- A fetch script (`scripts/fetch_benchmarks.py`) that pins the source by
  commit, verifies hashes, and writes to `.cache/benchmarks/`.
- One bench target per family under `benchmarks/harnesses/`, using only the
  public interface, printing one TSV row per instance and a summary.
- Raw outputs kept locally. Recorded numbers in `benchmarks/README.md`
  with commit, machine, limit and run count.

Metrics:

| Metric | Definition | Status |
| --- | --- | --- |
| Solved | `Optimal` within the limit, residuals in `f64` on the original problem | Done |
| Time | Shifted geometric mean, shift 10 s, unsolved counted at the limit | Done |
| Iterations | Shifted geometric mean, deterministic | Done |
| Objective error | Relative to the reference objective | Done |
| Warm-start ratio | Median iterations warm over cold on a sequence | Done for the control LP |
| Latency | p50, p95, p99 of solve time on a sequence | p50 and p95 done |
| Peak memory | Resident set peak for one instance in one process | Not done |
| Gap over time | Primal and dual bound trace, for MILP later | Not done |

To add:

- **Peak memory.** Run one instance per process with `--only` under
  `/usr/bin/time -l` on macOS or `/usr/bin/time -v` on Linux and record the
  peak resident set. A counting allocator would need `unsafe`, which the
  crate forbids.
- **Paired timing.** For any A against B timing claim, alternate A and B at
  least five times and report the median ratio. Single runs on a shared
  machine are not evidence. Iteration counts are deterministic and need one
  run.
- **A compare script** that diffs two result TSVs: instances gained, lost,
  and the iteration ratio.

## Testing under resource limits without special hardware

- **Linux arm64 container on Apple Silicon.** `docker run --cpus=2
  --memory=2g` runs native arm64 code under a hypervisor. It gives a fair
  picture of a small ARM board in everything but cache size and memory
  bandwidth. Use it for the tiny and small tiers.
- **Browser.** Build for `wasm32`, run in headless Chromium with WebGPU, and
  on a phone. This is the honest test of the WebGPU path.
- **Relative metrics first.** Warm-start ratio, iterations, peak memory and
  scaling with size carry across machines. Absolute milliseconds do not.
- QEMU emulation is unsuitable for timing.

## What the current numbers say

See `benchmarks/README.md` for tables. Three readings:

1. `f32` and `f64` are close on Netlib: 86 against 87 solved at `1e-4`, 82
   and 82 at `1e-8`, mean iteration counts within 1 percent (**measured**).
2. Four instances fail at `1e-4` in 10 s in `f64`. See `04-milestones.md`
   for what a longer limit shows.
3. On the control LP a plain warm start saves 12 to 20 percent of the median
   iterations and a shifted one 25 to 40 percent (**measured**, one run,
   deterministic counts).
4. Preconditioning moves single instances by an order of magnitude in either
   direction. Aggregate counts hide that. Keep per-instance diffs.
