# Benchmarks

[Sampling study](sampling.md) · [Latest sample](report/README.md) · [Runner options](../bench/README.md) · [Raw results](results/) · [Twenty solver regressions](solver-regressions.md) · [Experiment history](experiments.md)

## Mittelmann benchmarks

| Suite | Local runner and results |
| --- | --- |
| [Large SOCP](large-socp.md) | 18 CBLIB models, with a resumable downloader and comparisons against Clarabel, SCS and ECOS |
| [MISOCP](misocp.md) | [Paired CPU runs](misocp-search.md) on 47 models, earlier SCIP comparisons and independent objective intervals for [shipping](misocp.md#independent-shipping-check) and [service assignment](misocp-search.md#independent-service-check) |
| [LPfeas, LPopt, MILP, convex QP and NLP](mittelmann.md) | Selected public inputs, LP basis checks and two translated AMPL problems |

## Compare solvers by family

![Accepted solves and paired speed wins on the 354-model panel](results/sampling/results.png)

Start with `mise run bench -- --profile sample`. It selects 24 models per native
family and compares all twelve small NLPs. For a closer comparison run
`--profile calibrated` with the same seed. The [sampling study](sampling.md)
explains the error estimates, limits and solver choices.

## Run a benchmark

The [December 30 MILP comparison](milp-sample.md) includes the
24-model sample, the 72-model panel, transformed formulations,
independently enumerated inputs and memory traces.
[Recount the supplied and audited scores](milp-sample.md#reproduce-the-comparison)
from the saved rows or rerun the comparisons on new binaries.
The [delivery comparison](milp-delivery.md) adds eight families with
stock limits, dispatch charges and competing suppliers.
The [shared-vehicle study](milp-fleet.md) measures divisible loads,
longer calendars and a public delivery model at several search limits.
The [follow-up](milp-calendars.md) tests reused prices, longer
schedules and changes to physical units.
The [coordinate study](milp-coordinates.md) shifts binary choices
to consecutive integers, varies shared production limits and measures
Rust allocation requests inside each solve.
The [transport and cycle study](milp-transport.md) compares shipment
prices, exact reference checks, CPU work and memory. It also examines
a public model whose cheapest plan passes only within tolerance.
The [inventory study](milp-inventory.md) checks direct and cumulative
balances, changing tariffs and tight capacity against exhaustive
stock transitions. The [periodic timetable study](milp-windings.md)
measures CPU work on complete solves and lower bounds on interrupted
searches. It also checks 192 schedules by exhaustive enumeration.
The [signed column study](milp-copies.md) splits a decision across
two variables. It checks projected points, exact generated optima
and cumulative allocation counts across three builds.
The [route study](milp-routes.md) checks fixed fees, bottlenecks
and optional reserves against independent enumeration, then measures
how much search and memory the solver saves on rewritten inputs.
The [shift study](milp-shifts.md) checks changing workloads, due dates
and resource scales against an independent enumeration of future loads.
The [grouping study](milp-groups.md) compares schedules, partitions,
allocations and binary products on 518 generated models. It also checks
the quality of unfinished searches at fixed LP limits.
The [binary choice and production study](milp-choices.md) revisits
those limits, checks 364 generated models and reports which changes
increased allocation counts, peak memory or search work.
The [binary frontier study](milp-frontiers.md) checks independent
answers on 1,014 cover and tree models, reports partial bounds and
measures allocation reuse across 842 paired solves.
The [load and scheduling study](milp-restored.md) checks six public
models in 66 layouts each, compares 351 generated inputs with independent
answers and repeats the sample 49 times per model.
The [production line study](milp-lines.md) checks `tr12-30` and
5,772 generated models, including larger orders and fractional
capacity prices. It tracks the work spent finding a plan and
verifying the bound. The [competing orders study](milp-orders.md)
checks the remaining gap, adds five families of price and demand
patterns and measures the cost of proving optimality on 8,246 inputs.

The [December 26 results by problem](hillclimb.md#results-by-problem)
link to the paired comparisons, failed checks and reproduction
commands. The full panels cover 72 integer, 41 continuous cone
and 47 mixed-integer cone models. The [December 28 comparison](regressions.md#results-after-the-repairs)
repeats these panels after the repairs. It includes [fixed node
limits](regressions.md#repeating-a-fixed-cap) and [separate LP
and QP controls](regressions.md#linear-and-quadratic-controls).

From the repository root, run `mise trust` once in a fresh clone.

To recount strict passes on the three saved panels, run
`mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair --fail-on-loss`.
The report pairs the original input order by model and round. It checks
for missing or duplicate trials and compares pass flags with deadlines,
solver decisions and recorded cone errors. The runners check the full
solution vectors. The report exits with status 1 if the new build
fails any trial that the baseline passed.

Add `--node-source benchmarks/results/climb/mip-cumulative.tsv` to
check the fixed-node comparison too. The report rebuilds the caps
from the shared timeouts, checks the recorded violations and gaps, and
shows time with and without models that closed early. With this
option, `--fail-on-loss` also flags a lost point or proof, a worse
cost, a weaker bound or a wider gap in any capped pair. Timing
changes are reported separately. `mise run bench-test` checks the
saved tables against each preceding replay as well. A new gain cannot
offset a lost strict pass for another model or round. These tests read
stored results. Run fresh comparisons to measure a new binary.

The [MILP progress report](../scripts/report_miplib_progress.py) also
compares costs, bounds and gaps at the deadline. The `_wins` fields
count individual rounds. The `_median_wins` fields count models whose
median improved in one input order. Each `_median_pairs` denominator
includes only models with checked values for that metric on both
builds in every round. A win for `baseline` means the newer build
lost ground. Use both sets of counts to see isolated losses.

Use `--medians` to see the individual models behind those counts.
For each metric, the two `_rounds` columns count finite, checked values.
A median appears only with a full set of rounds. The `change` column
reports `win`, `tie` or `loss` from the newer build's perspective,
`baseline-only` or `jkopt-only` for a single complete side, and
`incomplete` when neither side has all rounds. Gap comparisons use
models with a published optimum. The table keeps each input order
separate. To review the latest replay, run

```sh
mise exec -- python3 scripts/report_miplib_progress.py compact \
  benchmarks/results/repair/mip-cumulative.tsv --medians
mise exec -- python3 scripts/report_miplib_progress.py orion \
  benchmarks/results/repair/orion-local.tsv --medians
```

| Goal | Command |
| --- | --- |
| [Check games, LPs, QPs and MILPs against known optima](problems.md) | `mise exec -- cargo bench --locked --bench known_optima --features direct -- games` (also `continuous` or `mixed`) |
| [Compare cold and warm trajectory solves](../docs/trajectory.md#measure-repeated-solves) | `mise exec -- cargo bench --locked --bench trajectory` |
| [Compare gated seeds and adaptive shooting](trajectory-seeds.md) | `mise exec -- cargo bench --locked --bench trajectory -- --seeds` or replace `--seeds` with `--adaptive` |
| [Compare derivative paths and controller budgets](trajectory.md) | `mise exec -- cargo bench --locked --bench trajectory -- --scaling` |
| [Compare MILP incumbent hints across cost changes](milp-hints.md) | `mise exec -- cargo test --release --locked --test milp hints_follow_one_cost_change_per_solve -- --nocapture` |
| [Compare MILP histories over 50 successive changes](milp-sequences.md) | `mise exec -- cargo bench --locked -p jkopt --bench milp_reoptimization` |
| [Measure host timing and fallback use at 50 and 200 Hz](onboard.md) | `mise exec -- cargo bench --locked --bench onboard` |
| [Compare merit and funnel SQP](funnel.md) | `mise exec -- cargo bench --locked -p jkopt --features trajectory-check --bench nlp -- --funnel` and `mise exec -- cargo bench --locked -p jkopt-flight --bench trajectory -- --funnel` |
| Test the nonlinear solver without downloads | `mise exec -- cargo bench --locked --bench nlp` |
| [Check accuracy on ill-conditioned NLPs, LPs and QPs](conditioning.md) | `mise exec -- cargo bench --locked --bench conditioning` |
| [Replay the three public Orion comparisons](orion.md) | `mise exec -- uv run scripts/check_orion.py` |
| [Test dense rows and coupled nonlinear objectives](coupling.md) | `mise exec -- cargo bench --locked --bench coupling` |
| Check setup on nine models | `mise run bench -- --quick --cpu` |
| Preview a reproducible rotation | `mise run bench -- --profile sample --seed 42 --dry-run` |
| Remeasure the panel and check sampling error | `mise run bench -- --profile panel` |
| Run or resume the full native comparison | `mise run bench` |

The native runner fetches inputs as needed. A full run can take several GB
and hours to days. Repeat the same command to resume. Open
`benchmarks/runs/<run>/report/README.md` for per-instance results.
The Rust harnesses above run separately and print TSV to standard output.

## Find results by problem

| Family | Start here | More detail |
| --- | --- | --- |
| Smooth nonlinear | [SQP and L-BFGS](nlp.md) | [Large constrained problems](nlp.md#large-constrained-problems) |
| Linear | [Netlib](netlib.md) | [Simplex](netlib.md#simplex) · [Infeasibility checks](netlib.md#independent-infeasibility-checks) |
| Quadratic | [Maros–Mészáros](maros.md) | [Solver comparisons](maros-comparison.md) · [QP setup](quadratic-setup.md) |
| Second-order cone | [CBLIB](conic.md) | [Sparse affine cones](conic.md#sparse-affine-socps) · [Dense affine cones](conic.md#general-affine-cone-programs) · [Certificates](socp-certificates.md) · [GPU projection and displacement witnesses](cone-displacement.md) |
| Mixed integer | [MIPLIB](milp.md) | [Gap comparisons](solver-recovery.md#mixed-integer-results) · [Holdout](holdout.md) · [Start choices](starts.md) · [Set covers](covers.md) · [Peak loads](peak-loads.md) · [Freight](freight.md) |
| Control | [MPC and clearance](control.md) | [Robust MPC](robust-mpc.md) |
| PyTorch | [Layers](layers.md) | [Higher derivatives](layers.md#higher-derivatives-and-replay) · [H100](layers.md#h100-paired-layer-runs) |
| GPU and browser | [Device comparisons](devices.md) | [Repeated solves](devices.md#repeated-solves) · [Changing assignment costs](assignment-sessions.md) · [Browser](devices.md#browser) |

## Read a comparison

Start with the [weighted sample report](report/README.md) and [full panel](sampling.md).
[Earlier solver recovery runs](solver-recovery.md) use different limits. Check the tolerance, time
limit, hardware and verification criteria before comparing timings.
A small median gap can hide missing results. Check shared cases and the
ranking with missing results last. For nonlinear models, a small KKT
residual measures first-order stationarity and feasibility.

When recording results, save the revision, machine, limits and trial count.
Stage local measurements in `.cache/runs/` and include the raw rows for
published comparisons under [results/](results/).
