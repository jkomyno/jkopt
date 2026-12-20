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

```sh
mise run bench
```

The same command starts or resumes the full native solver comparison. First
run `mise trust` in a new clone. Inputs are fetched and verified as each suite
starts. Allow several GB for datasets and hours to days for a full run.
Use `mise run bench -- --quick` to test the setup on nine problems. Use
`--dry-run` to preview CPU counts without downloading datasets or starting jobs.

## Categories

The default includes all four categories and the HSD experiment. For a single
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

## GPU selection

Local runs keep CPU results for comparison. Add `--cpu` to skip GPU probing. On macOS, the runner probes Metal
through wgpu. On Linux it tries CUDA first when NVIDIA devices or tools are
present, then wgpu for Vulkan-capable GPUs including AMD and Intel. Software
renderers are excluded. CUDA uses `f64` and wgpu uses `f32`. If initialization
fails, the CPU still runs. Individual failures after a successful probe stay
in the report. Solve times include device initialization in a fresh process.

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
| `solve_ms` | The solver call alone, after the model is read. |
| `wall_ms` | The adapter process, including start-up, reading and checking. |
| `status`, `raw_status` | The normalized termination and what the solver said. |
| `checked` | An independent check, outside the timed region, accepted the answer at the cell's tolerance. |
| `ref_error` | \|objective − reference\| / max(1, \|reference\|) against the manifest's known optimum. |
| `gap` | The relative duality gap recomputed from the returned points, or the MILP gap between incumbent and bound. |
| `primal`, `dual` | Independent residuals in original units. |
| `iterations`, `nodes` | As the solver reports them. |
| `first_incumbent_ms`, `peak_mib` | Time to the first integer point and peak memory, where measurable. |

Timings use milliseconds internally. Markdown and terminal output use ns, µs,
ms, seconds or longer units according to size. The speedup table divides each
competitor’s median by jkopt’s median on each jointly verified instance and
reports the geometric mean and pair count. Values above 1× favor jkopt.
Precision medians use each solver’s verified results. Read the coverage counts
alongside them. Unavailable packages and license limits are excluded from
coverage and suppress the full-suite time aggregate for that solver.

The renderer counts an instance as solved only if every trial was checked.
It reports the shifted geometric mean of the median solve time, counting unsolved
instances at the time limit, with a 10 ms shift for continuous families and 1 s
for MILP. Relative columns divide by `jkopt/cpu-f64`. *Paired / jkopt* is the
geometric mean of per-instance ratios over instances both solvers solved. With
several trials, only nonoverlapping timing ranges count as faster or slower.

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
