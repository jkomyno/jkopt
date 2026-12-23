# Comparing Blood with jkopt 0.1.3 on the same numerical work

**The controlled CPU test favored Rust on all 200 inputs.** Blood took
1.49 times as long at the median to advance the same PDHG iterations.
The broader solver test also favored Rust at the median. Blood used less
peak resident memory. Neither test supports a 2× CPU speedup.

This experiment uses single-thread binary64 on an Apple M5 Pro running
macOS 27.3 arm64. The reference is jkopt
[`v0.1.3`](../../src/lib.rs) at `3d36484194948a87a15cf5006ed9a8645bc3b1e2`.
The [build](build.sh) checks the source tree, Cargo manifest and lockfile
against that tag. It compiles separate Rust and Blood executables.
Blood uses the shared [input parser](../mps.blood), [model types](../model.blood)
and the code here. Its only declared foreign functions are four math
functions. It has no access to the Rust solver, expected results or test
seeds. The [broader port and its bindings](../README.md) use other algorithms.

## How closely do they match?

The [Rust driver](runner.rs) and [Blood driver](main.blood) read the
same MPS or QPS file. The [replay](replay.py) compares parsed costs,
offsets, bounds, sparse row offsets, indices, values and integer columns.
It checks floating-point bit patterns including signed zero. A tolerance
of 1e-6 controls solver termination. The comparison allows zero difference.
The [generator](../cases.py) checks feasibility and optimal cost independently.

| Test | Inputs | Solution checks | Additional MILP progress checks | Individual primal steps |
| --- | ---: | ---: | ---: | ---: |
| [Original suite](../../benchmarks/results/blood-reference-replay-0.1.3-m5-pro.jsonl) | 200 | 18,819 | 4,266 | 70,917 |
| [Fresh seeds](../../benchmarks/results/blood-reference-holdout-0.1.3-m5-pro.jsonl) | 200 | 18,222 | 4,277 | 70,986 |
| [PDHG on the original suite](../../benchmarks/results/blood-reference-continuous-0.1.3-m5-pro.jsonl) | 200 | 4,774 | — | 48,685 |

All comparisons passed. Fresh seeds use `holdout/` followed by the
original model stem. All 200 hashes differ from the original set.
This tests new instances within the same 12 families. The third row
runs through at most 1,000 iterations and relaxes integer restrictions.

* **80 LPs** use [revised simplex](ref_simplex.blood), including
  [basis updates](ref_simplex_factor.blood) and sparse pricing.
  Every iteration limit from zero through completion is checked, plus
  the final limit of 1,000,000. The comparison includes status, iterations,
  restarts, objectives, residuals, primal and dual vectors and basis sides.
* **48 MILPs** use [capacity optimization](ref_milp.blood),
  [cover search](ref_milp_cover.blood) or [branch and bound](ref_milp_tree.blood),
  including [cut selection](ref_milp_mir.blood) and [feasibility jump](ref_milp_jump.blood).
  The node limit is 10,000. Replay also checks one iteration beyond
  completion. It compares method, status, iterations, nodes, incumbent,
  cost, violation, best bound, gap and presence of a first incumbent.
  A second pass enables Rust's progress handle to compare initial and
  strengthened root bounds, completed tree LPs and MIR rounds.
* **72 convex QPs** use [PDHG](pdhg.blood), [scaling](scaling.blood),
  [residual checks](kkt.blood) and the [quadratic split](ref_split.blood).
  The [Rust hook](trace.rs) and Blood emit every projected primal point
  in original units. Replay compares the iteration number and all coordinates.
  Full result checks use 22 fixed limits, the last two iteration counts
  and the final budget. The timed Rust build has hooks disabled.

An iteration limit starts a new solve. These checks cannot establish
that every internal branch, scratch allocation or failed heuristic is
identical. The fixed-work engine test below offers the closest comparison
for evaluating the languages.

## Timings

Each cell divides the Rust measurement by the Blood measurement for
each model and takes the median of those ratios. **Above 1 favors Blood.**
The RSS column uses the same convention. Each model gets equal weight.

| Family | Models | Engine elapsed | Solve elapsed | Process CPU | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| **All** | **200** | **0.669** | **0.858** | **0.965** | **1.202** |
| Assignment | 16 | 0.514 | 0.712 | 1.038 | 1.198 |
| Packing | 16 | 0.565 | 0.858 | 0.959 | 1.257 |
| Narrow | 16 | 0.594 | 0.862 | 0.966 | 1.294 |
| Balances | 16 | 0.600 | 0.877 | 1.019 | 1.267 |
| Chains | 16 | 0.669 | 0.763 | 0.896 | 1.192 |
| Knapsack | 16 | 0.722 | 1.180 | 1.071 | 1.157 |
| Vertex cover | 16 | 0.612 | 0.955 | 1.049 | 1.578 |
| Fixed charge | 16 | 0.662 | 1.383 | 1.129 | 1.804 |
| Box | 18 | 0.694 | 0.712 | 0.731 | 1.116 |
| Budget | 18 | 0.674 | 0.767 | 0.937 | 1.121 |
| Smoothing | 18 | 0.886 | 0.910 | 0.935 | 1.125 |
| Covariance | 18 | 0.782 | 0.859 | 0.916 | 1.159 |

**Engine elapsed** comes from the [fixed-work test](engine_bench/README.md).
Both engines advance 64 warmup steps and 32 measured batches of 64 steps.
The test compares scaled data, step sizes, movement, both candidate vectors
and auxiliary drift after each batch before timing. Integer models contribute
their continuous relaxations. The timed interval excludes parsing, scaling,
restarts, stopping checks, simplex and branching. Across six rounds, the
median ratio ranged from 0.667 to 0.677. The [raw engine trials](../../benchmarks/results/blood-reference-engine-0.1.3-m5-pro.jsonl)
also include child CPU time.

A [longer repeat](../../benchmarks/results/blood-reference-engine-long-0.1.3-m5-pro.jsonl)
kept the same binaries and raised the measured work to 256 batches
(16,384 steps). Blood took **1.48× as long** inside the loop and used
**1.35× as much process CPU time** at the paired median. Rust won both
metrics on all 200 models. The longer run reduces the share of process
time spent on fixed startup and parsing costs.

**Solve elapsed** measures fresh solver creation, solution and teardown
on a parsed problem, including basis extraction where applicable. Each
child runs six fresh solves and emits the last answer. The [timing driver](time_solves.py)
checks it against the replay digest. It discards the first elapsed sample
and takes the median of five. Each model has six pairs of fresh processes
with alternating order. We take each implementation's median across trials
before dividing. Blood won 50 of 200 models. Only fixed_charge-03 reached
2× at 2.007×. The median across models ranged from 0.843 to 0.874 by round.

**Process CPU** counts child user plus system time reported by `wait4`,
including launch, parsing once, all six solves, result formatting and exit.
Blood won 83 cases. None reached 2×. Blood used 3.6% more CPU time
at the paired median. [All solver trials](../../benchmarks/results/blood-reference-solver-0.1.3-m5-pro.jsonl)
include individual timings, order, model hashes and peak resident bytes.

## Memory and executable size

Blood's peak RSS was lower on all 200 models, by 16.8% at the paired
median. This includes runtime, code pages and allocator behavior. On
the last model of each family, macOS `leaks` reported zero leaked bytes
for each implementation after 100 fresh solves per process. The
[24 checks](../../benchmarks/results/blood-reference-leaks-0.1.3-m5-pro.jsonl)
do not measure allocation traffic or prove leak freedom for other paths.

The standalone **engine benchmark** executables occupied 751,400 bytes
for Rust and 350,978 for Blood. With local symbols removed from copies
using `strip -x`, they occupied 595,432 and 351,010 bytes respectively.
Both linked only libSystem. These figures include different parsers,
runtime code and diagnostic support. There is no equal-feature size
comparison for the full release.

## Checking generated bindings

The [Blood export](bindings/export.blood) exposes the comparison solver as
`jkopt_reference`. Blood emits the C header and [generates](../bindings/generator/main.blood)
the Python and JavaScript calls from it. These calls use one problem,
method and limit and return the same answer fields as the CPU study.
They are separate from the broader port's release-compatible interfaces.

| Host and math functions | Bit-identical final records | Independent optimum and feasibility |
| --- | ---: | ---: |
| Native C | 200/200 | 200/200 |
| Native Python | 200/200 | 200/200 |
| Chrome 159.0.8154.113 Wasm, default Math | 200/200 | 200/200 |
| Node 26.15.1 Wasm, system math | 200/200 | 200/200 |
| Node 26.15.1 Wasm, default Math | 183/200 | 200/200 |

The [native and Node runs](../../benchmarks/results/blood-reference-clients-0.1.3-m5-pro.jsonl)
and [offline Chrome check](../../benchmarks/results/blood-reference-browser-0.1.3-m5-pro.jsonl)
use the same 200 inputs as the timing run. The Wasm module imports only
`log`, `log10`, `exp` and `pow`. The Node entry point `createSystemReference(bytes)`
supplies these from the host math library via experimental `node:ffi`.
Call `close()` after the last solve. The browser entry point
`createReference(bytes)` defaults to JavaScript's `Math`. The largest observed absolute differences with Node's
default functions were 4.55e-13 in objective or residual fields, 1.78e-15
in primal coordinates and 4.45e-15 in dual coordinates. Status and counters
agreed. This result is specific to these runtimes and inputs.

See the [C client](bindings/check.c), [Python calls](bindings/check.py)
and [Wasm calls](bindings/check.mjs). Pass the UTF-8 model, two unsigned
64-bit integers for method and iteration limit, and a writable byte buffer.
Method codes are 1 for PDHG, 2 for simplex and 5 for MILP. A short buffer
returns the required size without writing. Negative results signal invalid
input (-1) or an unsupported path (-2). The five output lines contain
status and counters, numerical diagnostics, the primal vector, the dual
vector and basis sides. Binary64 numbers are decimal unsigned bit patterns.
The [reader](replay.py) shows how to decode them.

## Remaining differences

The reference build implements cold, single-thread CPU calls on the
paths described above. Some MILP recognizers only implement the rejection
path and stop with `Unsupported` when a specialized solver is needed.
Structural reductions and postsolve, large search trees, failed post-root
heuristics, large basis recovery and exceptional simplex certificates
remain incomplete. Rust uses a reusable solver, 32-bit sparse indices
and a boxed future for each engine batch. Blood uses a synchronous engine
and converts 64-bit model indices to 32 bits for the numerical loop.
Compiler versions and execution details are in the [engine notes](engine_bench/README.md).

The timed results exclude automatic method selection, warm starts, conic
or direct solvers, other precisions, parallelism, GPU kernels and binding
overhead. The earlier [functional comparison](../RESULTS.md)
covers more interfaces with different algorithms. CUDA and NCCL could
not run on the local Mac. No remote hardware was used.

## Reproduce

Run from the repository root with the pinned mise tools and the local
`v0.1.3` tag. Use fresh output paths for timings and leak checks.

```sh
mise run check-blood-reference
# Also builds and checks the comparison bindings and reruns the CPU replay.
mise run check-blood-reference-bindings
out=.cache/blood-port/matched
ref=blood/reference
mise exec -- uv run --no-project --python 3.12 python "$ref/replay.py" --holdout
mise exec -- uv run --no-project --python 3.12 python "$ref/replay.py" --continuous
mise exec -- uv run --no-project --python 3.12 python "$ref/time_solves.py" "$out/session-run.jsonl"
mise exec -- uv run --no-project --python 3.12 python "$ref/check_memory.py" "$out/memory-run.jsonl"
mise exec -- uv run --no-project --python 3.12 --with playwright python "$ref/check_browser.py"
mise exec -- uv run --no-project --python 3.12 python "$ref/report.py"
```

The memory check requires macOS. The browser check uses a local Chrome
installation and intercepts requests offline. [report.py](report.py) audits the archived
data against source hashes and prints the table. For a new solver run,
use `time_solves.py --summary` with its output path. Follow the
[separate build and run commands](engine_bench/README.md) for engine trials.
