# jkopt architecture audit

2026-12-20 · Base `4882d6a` plus uncommitted solver, controller, benchmark and documentation changes.
This is a read-only review of the product. Findings below are separate from
the [completed experiments](../PROBLEMS.md). No glossary or decision records
were found for these areas. The audit added only this planning directory.

**Top architecture recommendation — make iteration observation a deep
module.** A tutorial author should be able to follow a moving point without
learning restart scaling, residual cadence or GPU buffer ownership. Start
by measuring the CPU path. Fix silent browser relaxation before using
uploaded models in lessons.

## Execution order and status

The table tracks delivery against the original audit below. The SQP memory
finding in the ranked list also shipped locally in `4785a3b`.

| Order | Handoff | Dependency | Status |
| --- | --- | --- | --- |
| 1 | [Measure iteration observation](001-iteration-observation.md) | None for the experiment | Implemented in `93038e2` · [measurements](../benchmarks/iteration-observation.md) |
| 2 | [Protect integer uploads](002-browser-models.md) | Before tutorial release | Fixed in `84bac57` |
| 3 | [Correct the CLI dual label](003-dual-estimates.md) | Independent | Fixed in `fe3474d` |
| 4 | [Own fixed sparse patterns](004-fixed-sparsity.md) | Independent | Fixed in `01dff80` |
| 5 | [Avoid discarded threaded reductions](005-threaded-reductions.md) | Measure separately from 1 | Implemented in 1b4f8fb · [measurements](../benchmarks/threaded-reductions.md) |

## Ranked findings

Ranking favors concrete user harm and inexpensive verification. H means high
confidence in the cited behavior. M means the performance or design benefit
needs measurement. S, M and L effort mean hours, about a day and multiple days.

| # | Finding and impact | Category | Effort | Fix risk | Confidence | Evidence |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Browser preparation discards integrality and indicators. A binary optimum of 0 was shown as −0.49997. Reject unsupported restrictions before allocation. | Correctness | S | Low, intentional relaxations affected | H | `examples/web.rs:93-106`, `src/mps.rs:31-45`, `tests/milp_cli.rs:6-37` |
| 2 | A stopped LP printed a dual bound of 0 for an optimum of −1. Label estimates consistently. | Correctness | S | Low, text parsers | H | `src/main.rs:205-215`, `src/pdlp/mod.rs:351-355`, `src/pdlp/kkt.rs:307-316` |
| 3 | QpLayer can truncate fractional indices or retain caller-owned arrays. Mutation changes future coefficients and gradients. Validate before casting and snapshot once. | Correctness | S | Low, stricter inputs | H | `python/jkopt/qp_layer.py:137-140,157-180,203-206`, `python/jkopt/solver.py:51-57` |
| 4 | An initial SQP stop still allocates a dense BFGS matrix. At n=50,000 it requests 20 GB. Defer allocation until the first QP, preserving initial residual checks. | Memory | S | Low, initialization order | H | `src/nlp.rs:285-291,535-539,560-591`, `tests/nlp.rs:181-191` |
| 5 | Tutorial code receives a final string. Progress polling misses internal steps and intermediate candidates can be stale. Benchmark opt-in observation. | Architecture | M spike | Medium, timing and restarts | H | `examples/web.rs:43-82`, `src/pdlp/engine.rs:212-217,493-496`, `src/pdlp/mod.rs:1361-1422` |
| 6 | Threaded LP batches collect two result vectors even for unrecorded steps. Skip discarded reductions and preserve deterministic order. | Performance | S | Low, sum order | H behavior, M speed | `src/pdlp/engine.rs:417-431,450-461,493-496,717-742` |
| 7 | Projected MILP work is hidden during a retry. The full count appears only on return. Offset reported counters and withhold unlifted objectives. | Observability | S | Medium, nested cancellation | H | `src/pdlp/control.rs:70-77`, `src/pdlp/milp.rs:719-728,828-864`, `tests/control.rs:99-122` |
| 8 | Python sensitivity translates dimensions by English substrings and constructor errors to nondifferentiability. Preserve Rust error categories as the C adapter does. | Bindings | M | Medium, exception compatibility | H | `src/python.rs:1270-1272,1426-1440`, `python/jkopt/sensitivity.py:105-130`, `capi/src/lib.rs:249-257` |
| 9 | Multiple MILP heuristics own the same cutoff, timestamp and incumbent transition. Strict and tolerance-aware policies differ. Characterize before consolidating. | Architecture | M | Medium, pruning | H duplication | `src/pdlp/milp.rs:1926-1956,1984-1998,2245-2256` |
| 10 | CUDA grid reads both candidate vectors from every tile. For R by C tiles, Rn + Cm candidate values cross to the host where n + m suffice. Retain all cross terms. | Performance | M | Medium, uneven partitions | H volume, M speed | `src/pdlp/gpu.rs:890-914,931-935`, `src/pdlp/gpu/multi.rs:221-247` |
| 11 | Two exact eliminators handle dependent rows differently. The public benchmark assumes consistency while proof recovery explicitly checks it. Share tested rational elimination while keeping verification independent. | Consolidation | M | Medium, trusted inputs | H | `scripts/exact_socp.py:66-84`, `verification/recover.py:25-45` |

## Architecture candidates and deletion tests

**Strong — iteration observation** (5, 6, 7). Removing the web formatter
would leave four hard responsibilities with callers. They would have to
know which point is projected, undo coordinate transforms, distinguish
completed updates from measured residuals and decide when the device can
be read. Concentrate that knowledge at the solver and engine boundary.
Keep JavaScript as an adapter. This gives leverage to teaching and profiling
without changing solver decisions. Use separate tests for numerical parity
and callback latency.

**Strong — incumbent acceptance** (9). Removing one proposal generator
leaves several more copies of the acceptance rules. Keep domain search
local and centralize the signed comparison, first-discovery time and
replacement of checked incumbents. First characterize minimization,
maximization, late candidates, tolerance edges and improvements. The
benefit is locality when adding a heuristic. There is no evidence here
of incorrect pruning.

**Strong — model admission and result labels** (1, 2). Deleting the CLI
opt-in guard reproduces browser behavior. Removing the CLI dual label
branch loses no proof evidence. Keep policy with model and result semantics,
leaving transport adapters responsible for presentation. Start with
regressions before sharing anything across languages.

**Worth exploring — sensitivity errors and sparse ownership** (3, 8).
Deleting the four casts and two message classifiers leaves one input
validation decision and one error mapping. Resolve each once at its own
boundary. Preserve the difference between mathematical degeneracy, bad
input and numerical failure. Validate convenience wrappers against the
same underlying Rust variants.

**Worth exploring — GPU candidate ownership** (10). Deleting nonowner
copies leaves all the data used for assembly. Centralize which tile
supplies each vector, test uneven grids on CPU and defer latency claims
until hardware is available. Single-device pairing is intentional.

**Speculative — general exact reconstruction** (11). Removing the extra
eliminator would concentrate pivot logic. It would also connect standalone
benchmark scripts to the verification package. First separate the pure
arithmetic and prove identical outcomes on dependent and inconsistent
rows. Do not combine proposal generation with proof acceptance.

## Tutorial direction and trade-offs

1. **CPU per-step observation first.** A synthetic Wasm import of three
   numbers measured 4.75 ns per call in Bun. This excludes solver work.
   The [probe and parity protocol](001-iteration-observation.md) separate
   that cost from capturing a projected candidate. Unrecorded steps only
   write reflected state. Reconstructing original units requires scaling,
   cone transforms and center addition (`src/pdlp/mod.rs:1610-1640`).
   Recomputing KKT residuals every step can cost more than the callback.
2. **Compare live calls with playback.** CPU futures normally finish on
   the first poll (`src/pdlp/mod.rs:860-866`). A thousand callbacks can
   run before the first repaint. Measure trace collection separately from
   painting, include allocation and copying, and test thrown errors and
   attempts to reenter a borrowed session. Keep rendering off the solve path.
3. **Keep accelerator observations honest.** Existing paired reductions
   hide the first candidate (`src/pdlp/engine.rs:146-158`). For WebGPU,
   prefer observed checkpoints unless a lesson specifically needs device
   traces. A callback per submitted kernel cannot claim completed state.
   Never force `check_every = 1` to simulate observation because that
   changes the convergence-check and restart schedule.
4. **Describe other algorithms in their own units.** Simplex can count a
   set of bound flips at once (`src/pdlp/simplex.rs:2238-2244`). A direct
   step, SQP outer step and MILP node each have distinct meanings
   (`src/pdlp/direct.rs:532,621`, `src/nlp.rs:570,638`,
   `src/pdlp/milp.rs:1702,1832`). Expand after the PDHG experiment.

## Coverage and verification

| Surface reviewed | Evidence and assessment |
| --- | --- |
| Model construction, sparse matrices, MPS/QPS, indicators, CLI | `src/problem.rs:53,196`, `src/sparse.rs:99,166,218`, `src/mps.rs:31-86`. Keep validation and sparse layout local. Focus adapter tests on restrictions lost at conversion. |
| LP, convex QP, SOCP, simplex, automatic dispatch, direct refinement | `src/pdlp/auto.rs:410-514,632-681`, `src/pdlp/mod.rs:871-889,1008-1023`. Preserve warm starts and dispatch. Trace actual method transitions before optimizing fallback. |
| MILP, activation, batching and repair | `src/pdlp/milp/batch.rs:66,173`, `src/pdlp/milp/repair.rs:179-191,250-262`. Checked [larger fleet results](../benchmarks/fleet.md#root-repair) support work on full-search progress and bounds. |
| Nonlinear SQP, controls and limits | `src/nlp.rs:522-596`, `src/pdlp/control.rs:104-136`. Preserve cancellation and initial feasibility checks. |
| CPU, threads, partitions, CUDA grids, Metal via wgpu, browser | `src/pdlp/engine.rs:125-162`, `src/pdlp/gpu.rs:976-1013`, `examples/web.rs:93-114`. CPU step cost and device readback require separate baselines. |
| Rust, C/C++, NumPy, Python model, CVXPY, implicit derivatives and PyTorch | `src/lib.rs:55-68`, `python/jkopt/model.py:37`, `python/jkopt/cvxpy.py:62,89`, `src/pdlp/sensitivity.rs:100-128,321,410`, `src/pdlp/layer.rs:304,374`. Preserve distinct general sparse and batched quadratic paths. |
| Embedded plans, guidance, MPC, certificate recovery and Lean | `embedded/src/session.rs:92-106`, `embedded/src/kernel.rs:260-282`, `scripts/exact_socp.py:45-64`, `verification/certificate.py:182`. Static acceptance, exact replay and formal proofs have different guarantees. |
| Benchmark harness, teaching, packaging and CI | `bench/site/app.ts:231-252`, `bench/src/stats.ts:45-61`, `.github/workflows/ci.yml:18-38`, `mise.toml:11-24,82-93,182-198`. Fresh sessions matter for fair timing. Browser lint alone cannot catch semantic mismatches. |

The implementation passed `mise run check`, `mise run check-lean` and
Python script lint. The audit used source review, the CLI counterexample,
an existing Wasm artifact and an in-memory import microbenchmark. It did
not rerun wheel, release, C or browser build jobs, execute a real browser
render loop, benchmark CUDA or physical controllers, audit external
dependencies for vulnerabilities, or prove every specialist MILP routine.
The review covers feature families, with deeper reads on high-risk paths.
No external issues were filed.

## Findings considered and rejected

- A single universal iteration count would bury algorithm-specific semantics.
- Replacing f64 verification with engine precision would weaken an intentional
  invariant. Preserve independent checks even after consolidation.
- Splitting MILP files purely by size moves complexity and leaves ownership
  unchanged. Prefer characterizing acceptance policies first.
- The initial and final values returned by the browser objective accessor
  are deliberately separated by the documented original-cost convention
  (`examples/web.rs:23-35`). No stale-cost bug is asserted.
- The measured MPC improvements rely on preview and exact positions. They
  do not justify promoting that simulation policy to a general default.
