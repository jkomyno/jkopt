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

The [MILP sample study](milp-sample.md) explains the 24-model sample and
72-model panel. [Recount both scores](milp-sample.md#reproduce-the-comparison)
using the supplied references or the separately audited ones.
Each study below links to its paired measurements and reproduction commands.

| MILP study | What changes across runs |
| --- | --- |
| [Fixed fees and recourse](milp-recourse.md) | Shared charges and secondary flows on 5,120 independently priced networks |
| [Step and linear penalties](milp-penalties.md) | Tracing conflicts, closing `neos17` and checking 9,000 new trials against HiGHS |
| [Timetable pivots and large loads](milp-cutoffs.md) | 60 sample passes, 1,362 timetable trials and 1,656 independent schedule checks |
| [Production choices across periods](milp-production.md) | 65 of 72 audited, 520 changes of form or order, and 1,344 independent trials |
| [Quantities in different units](milp-conversions.md) | 50 sample passes, 944 generated trials and 1,568 purchase checks |
| [Independent budgets and private slacks](milp-conversions.md#two-budgets-and-large-private-slacks) | 65 of 72 audited on both converted layouts, 256 budget trials and 512 slack repairs |
| [Changing costs, units and origins together](milp-combined.md) | 27 sample passes, 472 independent trials and 70 replays at matched LP limits |
| [Recovering prices after changes of units and origins](milp-price-shifts.md) | 113 sample passes, 12 compact layouts at 64 LPs, 1,935 pairs of heap measurements |
| [Integer bounds on production networks](milp-lot-network.md) | 140 networks in five layouts, 62 sample passes and 1,607 pairs of heap measurements |
| [Split balances with decimal charges](milp-decimal-balances.md) | 140 sample passes, five compact passes and 1,351 pairs of heap measurements |
| [Sharing trucks under a fixed LP budget](milp-fleet-tariffs.md) | 19 delivery layouts, 66 sample passes, 560 generated cases and 1,359 pairs of heap measurements |
| [Delivery schedules with scarce stock](milp-fleet-inventory.md) | 1,854 generated trials, 19 public delivery layouts, 84 sample passes and 2,856 pairs of heap measurements |
| [Sharing trucks across separate inventories](milp-fleet-pools.md) | 1,603 new inventory trials, 1,854 earlier controls, 90 sample passes and 4,497 pairs of heap measurements |
| [Busy dates and discounted visits](milp-fleet-busy.md) | 1,910 new schedules, 3,457 earlier controls, 96 sample passes and 6,539 pairs of heap measurements |
| [MILP and simplex buffers](milp-buffers.md) | Allocation probes for public models, random penalties and 91 Netlib LPs |
| [Overlapping switch requirements](milp-memberships.md) | Counting shared contributions, exchanging switches and replaying 16,427 cover trials with one LP |
| [Rectangle schedules](milp-schedules.md) | Exact waiting costs, independent reversals and heap measurements on 2,184 development and 256 fresh instances |
| [Delivery](milp-delivery.md) and [shared vehicles](milp-fleet.md) | Stock limits, dispatch charges, divisible loads and competing suppliers |
| [Calendars](milp-calendars.md) and [shifts](milp-shifts.md) | Schedule length, workload, due dates, resource units and price reuse |
| [Integer coordinates](milp-coordinates.md) and [signed copies](milp-copies.md) | Binary origins and decisions split across linked columns, with heap counters |
| [Transport](milp-transport.md) and [routes](milp-routes.md) | Shipment prices, route structure and a cheapest plan that passes only within tolerance |
| [Inventory](milp-inventory.md) | Direct and cumulative balances, changing tariffs and tight capacity |
| [Periodic timetables](milp-windings.md) | CPU work on complete solves, bounds at fixed limits and 192 exhaustively checked schedules |
| [Groups](milp-groups.md) and [binary choices](milp-choices.md) | Schedules, partitions, products, resource use and quality at fixed LP limits |
| [Covers and trees](milp-frontiers.md) | Independent answers on 1,014 models and heap use across 842 paired solves |
| [Load and scheduling](milp-restored.md) | Six public models in 66 layouts each and 351 independently checked inputs |
| [Production lines](milp-lines.md) and [competing orders](milp-orders.md) | Setup costs and prices, demand histories and the work of closing the last gap |
| [Local balances and costs](milp-elimination.md) | Signed rates, overlapping groups, continuous surcharges and infeasible budgets |
| [LP throughput](milp-throughput.md) | MILP search at fixed LP limits and deadlines, allocation reuse and independent LP and QP checks |
| [Continuous placements](milp-placements.md) | Affine alternatives, separate start and finish prices, coupled clearances and recovery after introducing slacks |
| [Equivalent MILP objectives](milp-charges.md) | Moving prices across balance rows, single-LP tests on 20 generated families and recovery of partial bounds |
| [Peak loads and large totals](milp-loads.md) | Resource choices, long intervals and recovery of continuous totals in the original coordinates |
| [Timetable pivots](milp-pivots.md) | Work vector reuse across 97 sample presentations and new networks and fares |
| [Inventory and delivery prices](milp-balances.md) | Stock intervals, whole orders, sign conflicts, 17,832 one-LP trials and 113 trials per sample model |
| [Purchased capacity](milp-purchases.md) | Whole lots, signed loads, coupled networks and 185 trials per sample model |
| [Shared production lines](milp-horizons.md) | Joint capacity prices, competing orders, 10,702 new schedules and 201 trials per sample model |
| [Large private slacks](milp-slacks.md) | Selecting switches at a lower bound, reconstructing large coordinates and checking 10,152 generated trials |
| [Shared switches](milp-branches.md) | Cyclic inventory, weighted covers, network paths and 225 trials per sample model |
| [Timetable branch bounds](milp-dual-checks.md) | Both sides of a branch at fixed time, LP and pivot limits on 42 fresh inputs |
| [Timetable checkpoints](milp-durations.md) | Instructions and heap space at equal pivot counts, 888 generated trials and four deadline replays |
| [Timetable bounds](milp-durations.md#stronger-bounds-before-a-pivot) | Two row prices, 1,140 generated trials and 56 fixed-pivot replays |
| [Optional reservations and inventory](milp-optional-paths.md) | Shared bookings, bill prices, 21,700 generated trials and 297 trials per sample model |
| [Clock origins and binary costs](milp-origins.md) | 471 trials per MILP sample model, 1,671 allocation checks and 1,230 timetable comparisons |
| [Split shipments](milp-shipments.md) | Capacity cuts and path pricing on 2,064 networks, 112 constructed examples and 63 public cases |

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
