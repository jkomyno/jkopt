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
mise run bench                         # local jkopt sample and report
mise run bench -- --list                # profiles
mise run bench -- --cpu                 # skip GPU builds and probes
mise run bench -- --profile hsd        # 60 LP relaxations, two trials per method
mise run bench -- --profile qp --solver jkopt
mise run bench -- --profile lp --solver jkopt --solver highs
mise run bench-render                   # combine recorded runs by machine
mise run bench-site                     # build and serve the page
```

After `mise trust`, the runner fetches missing inputs, checks their hashes and
builds the workers. The default `local` profile runs nine problems. The CPU
uses automatic selection plus explicit HSD for LPs and PDHG for LPs and QPs.
The `smoke` profile also exercises external solvers. For a longer GPU comparison
use `--profile gpu`. The `hsd` profile fetches about 128 MB and checks each
certificate against the expected status. The `milp` profile can download
over 2 GB. Both are CPU-only.

Narrow a run with `--suite`, `--solver`, `--instance` or `--trials`. Add
`--dry-run` to preview the plan without fetching datasets, probing hardware or
starting jobs. Local previews show the CPU plan. The runner writes machine
details, versions and settings to `benchmarks/runs/<run>/manifest.json`, appends
one measurement per solve to `rows.jsonl` and renders `report/README.md`.
Repeat the original local command with `--resume <run>` to skip completed rows
on the same machine, revision, solver versions and settings.

## GPU selection

Local runs keep CPU results for comparison. On macOS, the runner probes Metal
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
