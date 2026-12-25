# Benchmarks

This folder holds the tools that compare jkopt with other solvers, record every
solve as a JSON row, and render the rows into markdown tables and a web page.

| Path | Role |
| --- | --- |
| `src/profiles.ts` | The grids to run: suites, solver configurations, tolerances, time limits and trials. |
| `src/run.ts` | Expands a profile into cells and runs them one at a time through the adapter. |
| `solve.py` | The adapter. It lists suite instances and runs one solver on one instance with an independent check. |
| `src/schema.ts` | The row format shared by the runner, the renderer and the page. |
| `src/render.ts` | Turns runs into `benchmarks/report/*.md` and `benchmarks/report/summary.json`. |
| `site/` | The benchmark page, with recorded tables and an in-browser WebGPU run. |

## Run

From the repository root, run `mise trust` once in a new clone. The runner
installs its locked dependencies and prepares missing benchmark inputs.
Repeat the same command to resume an interrupted run.

| Goal | Command |
| --- | --- |
| Check setup on nine models | `mise run bench -- --quick --cpu` |
| Compare 108 models across five families | `mise run bench -- --profile sample` |
| Expand the same draw to 240 models | `mise run bench -- --profile calibrated` |
| Measure all 354 models and check the sample sizes | `mise run bench -- --profile panel` |
| Run the full native grid | `mise run bench` or `mise run bench -- --profile full` |

Add `--dry-run` to preview counts without solving or preparing datasets.
The full grid (`all`) can use several GB and take hours to days.

### Reproduce a draw

The [sampling study](../benchmarks/sampling.md) specifies the CPU limits,
competitors and strata. The default order replays the published sample.
To rotate it, run both commands with the same unsigned 32-bit seed.

```sh
mise run bench -- --profile sample --seed 42
mise run bench -- --profile calibrated --seed 42
```

Use `mise run bench -- --profile sample --expand` to launch a separate
calibrated run if any absolute pass-rate difference falls within the pilot's
historical 95th-percentile error for that family. The thresholds are 6.1,
15.8, 11.3 and 16 percentage points for LP, QP, SOCP and MILP respectively.
This optional check repeats the same seed and adds at most one run. It
requires the default output and trial count without filters. A close result
still warrants a full panel before making claims.

The [sampler](src/sampling.ts) uses [Knotkit](https://github.com/jkomyno/knotkit/tree/main/packages/sampling)
to shuffle within strata. A larger run starts a new measurement of every
selected model. The manifest records the seed, membership, group sizes,
weights and schedule. Changing the seed prevents accidental resume.

Unfiltered panel profiles include one separate [NLP comparison](nonlinear.py)
in `nlp.tsv`. The native grid still records LP, QP, SOCP and MILP in
`rows.jsonl`. A suite, instance or solver filter narrows the native draw
and skips NLP and population estimates. `--trials N` repeats native cells.
For a complete family, the report adds weighted pass rates and their
difference in percentage points. Missing peers suppress that comparison.
The full panel checks the two sample budgets with 5,000 new stratified
draws. Keep rare failures and application benchmarks under separate review.

### Cover every family early

Use `--balanced` for a new run that may be interrupted. Preview a small CPU panel with

```sh
mise run bench -- --quick --balanced --cpu --dry-run \
  --instance afiro --instance hs35 --instance chainsing-1000-1 --instance lots-4
```

Remove `--dry-run` to collect 22 trials at ten seconds each. One trial per
solver checks collection. It gives little evidence about performance variation.
To collect the full grid use `mise run bench -- --balanced --cpu`.

The `balanced-v1` schedule starts with one whole model for each selected family
in LP, QP, SOCP and MILP order. If a preferred model is filtered out, the first
eligible one in that family takes its place. The next blocks include a larger
LP, a second QP and lot size, an infeasible MILP, a control with no reference
and a difficult best-known case when selected. The rest keep their original
suite order. Within each model the solver rotation, trials, limits and
tolerances are unchanged. Each early model gets its own checkpoint.
Local runs prepare only that model when the data source permits it. Some
generators and archive downloads prepare the entire suite in one step.

New manifests record planned trial counts in `config.scheduledByFamily`.
Balanced runs also record `config.order`. The schedule hash covers every
ordered trial key. Use the same options when resuming. Keep the original
checkout and manifest for an older run.

## Categories

The default full grid includes all four native categories and the HSD experiment. For a single
category, append a profile such as `-- --profile qp`.

| Profile | Problems | Trials per tolerance | Limit per trial |
| --- | --- | ---: | ---: |
| `lp` | Netlib, infeasible LPs, assignment, generated and reordered models, controls and stress LPs | 3 at 1e-4 and 1e-8 | 60 s |
| `qp` | Maros–Mészáros, MPC, QPLIB, budgets, portfolios and coupled QPs | 3 at 1e-4 and 1e-6 | 60 s |
| `socp` | CBLIB and nested cones | 3 at 1e-4 and 1e-6 | 60 s |
| `milp` | MIPLIB and its subsets, lot sizing, stress models, allocations, timing and controls | 1 at 1e-6 | 60 s |
| `hsd` | 60 MIPLIB LP relaxations, also included in `lp` | 2 at 1e-4 | 30 s |

The comparison includes HiGHS, Gurobi, SCIP, Clarabel, PDLP, OSQP, PIQP,
ProxQP, SCS and ECOS where supported. The assignment suite reproduces the
Rust harness's costs at 64, 256 and 708 workers. SciPy independently checks
the pinned optima. The HSD experiment compares CPU auto, HSD and PDHG with
verified certificates. Browser WebGPU, framework-specific training benchmarks,
solution replay and warm-update experiments have separate protocols.

## Checkpoints and reports

`benchmarks/runs/<run>/` contains the following files.

| File | Contents |
| --- | --- |
| `manifest.json` | Machine, revision, solver versions and settings |
| `rows.jsonl` | One unrounded measurement per completed solve, including failures |
| `nlp.tsv` | Small analytical comparisons in unfiltered panel profiles |
| `report/coverage.svg` | Weighted pass rates for complete families in a single panel run |
| `checkpoint.json` | Progress through the last reported batch |
| `report/README.md` | Speedups, accuracy and coverage by suite and tolerance |
| `report/{lp,qp,socp,milp}.md` | Per-instance times, errors, gaps, residuals and iterations or nodes |
| `report/summary.json` | Machine-readable summaries |

A batch ends at the first complete instance after 50 measurements, or at a
suite boundary. All solvers and trials for that instance finish before it
appears in a table. After interruption the runner reuses every complete row,
including work since the last batch. Repeat the command with the same options,
revision, machine and solver versions. A finished run stays intact and the next
invocation starts a fresh one. For a custom `--out` directory also supply
`--resume <run>`. Use `mise run bench-render` to regenerate the combined report.
Each run has its own tables so revisions and machines stay separate.
To regenerate the checked-in sample report use
`mise run bench-render -- benchmarks/results/sampling/run`.

Counts by family refer to trials, including each scheduled appearance of an
input. Suite comparisons stay separate. Thirteen stress inputs repeat an
archive digest from another suite. Even their metadata can differ. For
example, `stress/supportcase22` lacks the best-known value 110 listed for
`miplib/supportcase22`. Neither entry establishes an optimum. Preserve both
sources and avoid pooling their results across suites.

## GPU selection

The three panel profiles use CPU only. Other local runs keep CPU results for comparison. Add `--cpu` to skip GPU probing. On macOS, the runner probes Metal
through wgpu. On Linux it tries CUDA first when NVIDIA devices or tools are
present, then wgpu for Vulkan-capable GPUs including AMD and Intel. Software
renderers are excluded. CUDA uses `f64` and wgpu uses `f32`. If initialization
fails, the CPU still runs. Individual failures after a successful probe stay
in the report. Solve times include device initialization in a fresh process.

### Reuse a measured route

The local `gpu` profile includes CPU PDHG in both precisions for LPs and
QPs. The family tables show the best checked CPU method and the device
times. The PDHG ratio divides CPU time by GPU time at matching precision,
tolerance and time limit. A dash means a complete checked pair was unavailable.

With at least three trials, the runner picks the lowest checked median on
all but the last trial of each model and shows how that choice did on the
last trial. A miss remains visible. To apply those choices to a fresh run,
set `RUN_ID` to the first run's ID.

```sh
mise run bench -- --profile gpu --solver jkopt --suite assignment --instance assignment-256 --trials 3
mise run bench -- --profile gpu --solver jkopt --suite assignment --instance assignment-256 --trials 1 --route-from "benchmarks/runs/$RUN_ID"
```

The runner requires a finished local GPU profile with the same machine,
revision, tracked changes and schema. It uses only available configurations
from the current plan. A missing match or failed validation keeps CPU auto.
The measurements still name the selected backend. Routing never changes a
competitor or an explicit solver device. Dry runs preview CPU options only.
This measures repeated inputs. It cannot predict performance on new models.

### Optional paid GPU run

With Modal credentials configured, `mise run bench -- --modal` sends the
tracked build and adapter sources plus the selected public inputs to Modal.
It runs only the seven continuous sample cases on one A100, with a 30-minute
container timeout. Use `--modal --dry-run` to preview without contacting Modal.
For other cases use a filtered GPU profile, for example
`mise run bench -- --modal --profile gpu --suite netlib --instance afiro`.
Remote runs stream rows back locally. They require a new output directory
and an explicit `--modal` each time. No other flag enables remote execution.

## Metrics

| Field | Meaning |
| --- | --- |
| `solve_ms` | Elapsed solver time after model reading. The native jkopt and Clarabel timers include solver construction. |
| `wall_ms` | The adapter process, including start-up, reading and checking. |
| `status`, `raw_status` | The normalized termination and what the solver said. |
| `checked` | The family checker accepted the result outside the timed region. Deadline compliance is recorded separately. |
| `ref_error` | \|objective − reference\| / max(1, \|reference\|) against the manifest's known optimum. |
| `gap` | The relative duality gap recomputed from the returned points, or the MILP gap between incumbent and bound. |
| `primal`, `dual` | Independent residuals in original units. |
| `iterations`, `nodes` | As the solver reports them. |
| `first_incumbent_ms`, `peak_mib` | Time to the first integer point and peak memory, where measurable. |

Timings use milliseconds internally. Markdown and terminal output use ns, µs,
ms, seconds or longer units according to size. The speedup table divides each
competitor’s median by jkopt’s median on each instance both solved on time and
reports the geometric mean and pair count. Values above 1× favor jkopt.
Accuracy medians use each solver’s on-time successes. Read the coverage counts
alongside them. Unavailable packages and license limits are excluded from
coverage and suppress the full-suite time aggregate for that solver.

An instance counts as solved only when all planned trials passed the family
check and each solver time was between zero and the time limit, inclusive.
Missing times and late returns count as unsolved.
The renderer reports the shifted geometric mean of the median solve time, counting unsolved
instances at the time limit, with a 10 ms shift for continuous families and 1 s
for MILP. Relative columns divide by `jkopt/cpu-f64`. *Paired / jkopt* is the
geometric mean of per-instance ratios over instances both solvers solved. With
several trials, only nonoverlapping timing ranges count as faster or slower.

### MILP evidence

The full grid targets a relative gap of `1e-6`. The panel profiles use
`1e-8` and also require reference agreement for their weighted pass rates. Feasibility, bound direction and agreement with known optima have
separate checks. Legacy comparison scripts retain their `1e-8` study default.
Schema 1 remains readable. Start a fresh run for schema 2.

A numerical completion needs a checked point and a consistent reported bound
within the gap target. Infeasibility needs a matching reference or an
independently replayed proof. The checker records these separately in `milp`.
The adapters currently provide no general MILP tree replay. Counts overlap.
A valid point can count on a timeout. Best-known values get signed improvement
(positive is better) and no error-to-optimum statistic.

The evidence counts cover on-time results. A late point describes the final
return only. Unavailable trials and incomplete blocks exclude that instance
from the available denominator. Objective, bound and gap rankings use
separate sets of on-time, unflagged pairs. Parentheses show how often only
jkopt or only its peer supplied a usable value among available pairs.

## Fairness

Solves run serially in an order that rotates per instance and trial. Every solver
gets one thread and its default settings unless the variant says otherwise.
First-order methods such as jkopt and PDLP stop at the cell's tolerance, while
simplex and interior point solvers usually overshoot it, so compare accuracy
columns along with time. Close other work before a run. The runner records the
machine but not its load.

## Commercial solvers

Gurobi runs through `gurobipy`. Without a license file, its pip package only
solves small models, and larger ones report `unavailable` or `error`. Set
`GRB_LICENSE_FILE` to use a full license. Read the license terms before
publishing results from a commercial solver. Some licenses restrict
publishing benchmarks.

## Add a solver

Add an entry to the adapter's registry in `solve.py` that maps the solver's statuses
to the schema and returns its point to the existing checker. Then add a
`SolverSpec` to `src/profiles.ts` with the families it supports and any
`uv --with` packages.
