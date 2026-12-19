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
mise run setup                            # once per clone
mise run bench -- --list                  # profiles
mise run bench -- --profile smoke         # a few minutes
mise run bench -- --profile lp --solver jkopt --solver highs
mise run bench -- --resume 202612191900-lp   # continue an interrupted run
mise run bench-render                     # every run under benchmarks/runs
mise run bench-site                       # build and serve the page
```

Add `--dry-run` to print the cells without solving. `--suite`, `--solver` and
`--instance` narrow a profile. A run writes `benchmarks/runs/<run>/manifest.json`
with the commit, machine and solver versions, and appends one line per solve to
`rows.jsonl`. Resuming skips cells that already have a row and refuses a run
recorded at another commit or with other solver versions.

## Axes

A cell is one family, suite, instance, solver configuration, tolerance, time limit and
trial. Solver configurations carry the device (CPU, WebGPU through wgpu, CUDA),
precision and thread count in their variant name. Profiles choose the grid.
The `gpu` profile adds jkopt on the GPU, the others compare CPU solvers.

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
