# Solver experiments and stress tests

[All benchmarks](README.md)

[QP coverage and remaining timeouts](solver-recovery.md) compares 138
quadratic programs, 91 LPs, 41 cone models and 72 mixed integer models.
It reports MILP gaps under both published and independently checked objectives.

[Scheduling bounds and precision](solver-followup.md) checks two
scheduling improvements, an exact optimum for `noswot` and residuals
near cone boundaries.

[Solver audit against 0.1.4](solver-audit.md) measures ten changes to
precision, search and verification. It includes a five-way MILP comparison
and separate LP, QP and cone results.

[Solver coverage and optimality gaps](solver-gaps.md) compares four solvers
on 72 integer models and reports LP, QP and cone verification results.

[Solver accuracy and performance review](solver-precision.md) covers
ten changes, independent block checks and the Netlib comparisons with
Gurobi and HiGHS.

[Peak assignments, grid loads and fleet scheduling](peak-and-grid.md)
reports a closed assignment bound, faster large grid solves and
two scheduling replays with independently checked costs.

[HSD witnesses and archive agreement](hsd-exact.md) separates
60 verified binary64 results from 58 archive matches and includes
the four new witnesses for independent replay.

[Packing proofs, simplex updates and fixed-radius plates](packing-and-plates.md)
reports two MILP comparisons, LP certificate recovery, conic memory
measurements and independent checks of both 180 grids.

[Plate loads and exact bounds](plates.md) checks disputed archive values,
compares solvers in original units and measures sparse Newton memory.

[LP proofs, unit balls and fleet scheduling](recovery.md) reports
verified improvements, remaining timeouts and the sparse solver's memory cost.

[Pivot selection, LP proofs, cones and fleet scheduling](solver-progress.md)
reports row-order tests, certificate recovery and held-out schedules.

[MILP basis rebuilds](pivots.md) compares pivot traces, heap allocation
and solve time at fixed node limits.

[Sparse LPs, schedule packing and unbounded LPs](solver-replay.md)
reports paired timings, allocation traces and certificate replays.

[M5 Pro speed, accuracy and memory](speed.md) compares Netlib, Maros,
MILP search, dense Metal auctions and host control experiments.

[SOCP certificates](socp-certificates.md) compare verified witnesses with
Clarabel and SCS. [MIPLIB 2017 Infeas](miplib-infeas.md) measures verified
infeasibility and unboundedness certificates from PDHG, automatic selection
and the homogeneous self-dual method of H-PDLP. [Robust MPC](robust-mpc.md) tests disturbances and
replays control QPs with OSQP and Clarabel. [Fleet scheduling](fleet.md)
compares initial schedules and search with HiGHS and SCIP.

[Exact and split quadratic steps](qp-splitting.md) measure the cuPDQPx
primal steps for QPs on all 138 Maros QPs, and a rejected PDHCG-II step.

[Solver family experiments](solver-families.md) compare simplex pricing,
sparse QP refinement and square epigraph elimination with HiGHS and Clarabel.
The [H100 experiment](layers.md#h100-paired-layer-runs) compares CUDA and CPU layers.

[Netlib follow-up](netlib-follow-up.md) covers automatic LP selection on
wide equalities and HSD refinement across 154 model and tolerance pairs.

[CPU traces](tracing.md) pair each model with its native hotspots,
peer timings and accuracy checks. Use the per-case table to find losses
and the repeated runs to check whether the timing ranges overlap.

[Structured solves](structured-solves.md) compares compact control QPs,
independent quotas and long cones. It also checks local feasibility on
Maros QPs and reports the limits of each comparison.

The [cross-suite comparison](pareto.md) reports checked coverage and paired
solve times for LPs, MILPs, quadratic programs and conic problems.
Start with the [remaining gaps](pareto.md#next-three-priorities) and
the [one-second Netlib comparison](pareto.md#netlib-trials).
To recompute the LP and QP sweeps and both QP retests
from the repository root, run

```sh
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat --quality
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat --ranges
```

The first command counts median timing wins. The second includes
the primal residual, dual residual and gap. The third counts only
nonoverlapping timing ranges as wins or losses. The retests reuse
models from the full QP sweep, so keep those counts separate.

At one second on [178 development models](conflict-cuts.md#one-second-comparison-with-highs-and-scip),
jkopt proved 20, HiGHS 5 and SCIP 4. On [60 held-out models](holdout.md#december-15-follow-up)
at 60 seconds, the counts were 11, 23 and 17 respectively. The same 60
models later guided development. In a
[ten-second regression run](holdout.md#project-replay), jkopt proved
24 cases. On the 52 shared inputs it proved 18 and HiGHS proved 10.
Seven HiGHS inputs failed to load and one more HiGHS result failed
the bound audit. A [later replay](pareto.md#mandatory-integer-costs)
reproduced 23 of those 24 proofs in both jkopt builds.
Two [integer pricing replays](pareto.md#integer-pricing) recovered
all 24 within the same budget, each with one trial per solver per model.
The [conflict learning and root cut study](conflict-cuts.md) also measures
incumbent quality at fixed LP budgets.

The [MILP presolve comparison](milp-presolve.md) measures fixed-column
elimination, coefficient tightening and reliability branching on capacity
models and MIPLIB.

The [accuracy and proof follow-up](refinement.md) covers 12,000 exact LP
checks, direct QP recovery and binary capacity proofs. The
[H100 replay](solver-review.md#nvidia-follow-up-on-december-15) measures CUDA cone projection.

The [solver review](solver-review.md) audits the 17 closed issues and
records follow-up runs on Netlib, MIPLIB, Maros, LIPMWALK and Metal.

## Progressive stress suite

Start with [the complete MIPLIB comparison](milp-9.md),
[airline crew scheduling](airline.md),
[six MIPLIB set partitioning models](partition.md),
[five MIPLIB nurse rosters](roster-proofs.md),
[time to a proved optimum](calendar-cover.md),
[calendar pricing](calendar-pricing.md), [roster exchanges](roster.md),
[time to a feasible integer point](incumbents.md),
[MILP child relaxations](reoptimization.md), [LP crossover](crossover.md),
[root LP experiments](root.md), [MILP comparison](milp.md) or the
[original stress sweep](stress.md). The [public LP and MILP
manifest](stress-sources.md) keeps integer reference objectives separate
from continuous relaxations. [Production planning](lots.md) supplies a
deterministic integer oracle. The [convex suite](convex.md) includes
matched cold and warm updates and a [browser replay](stress-browser.md).
