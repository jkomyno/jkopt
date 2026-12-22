# LP proofs, unit balls and fleet scheduling

These experiments started at `0ea25f9` on an Apple M5 Pro, macOS and
Rust 1.100. The release executables used one solver thread and binary64.
The solver changes are `1ff5748` for conic loads, `4cbcbfa` for HSD
and `266f4ab` for scheduling.
Some runs overlapped builds and other benchmarks. Treat times as individual
observations. The checks use original model data, including the archived
CBLIB objectives and the original fleet orders.

## Conic loads

The `direct` feature lets `Solver::new_socp` try a sparse Newton solve for
a linear load balanced by independent unit disks or balls. The model
must have free variables, one cost column, identity cone rows with heads
fixed at one, and homogeneous balance equations. The method works in
the dual, where each ball contributes a Euclidean norm. It smooths those
norms, reuses the symbolic factorization, and corrects the Newton solution
using the original equations. A dense load column stays out of the factor.
The recovered primal point and multipliers must pass the unsmoothed KKT
check. The trial checks half-budget limits between steps to leave time
for the usual solver. A factorization in progress can overrun its share.

The [half-second comparison](results/recovery/panel.tsv) used the same
41 CBLIB instances and a target of 1e-6 for both builds. Verified solves rose
from 19 to 21, adding `qssp30` and `qssp60` without losing any previous
passes. The shifted geometric mean fell from 0.2784 to 0.2519 seconds
with a ten-second shift and timeouts charged at the limit.

The [12-second development comparison](results/recovery/wide.tsv) used the
same target. The last column is a [repeat with the final solver](results/recovery/finalwide.tsv)
after fixing a stall when restoring a free-column equality. A small positive
slope can occur when that correction increases the smoothed objective.
An analytic disk test now checks the full step and the original coordinates.

| Input | Previous seconds | Trial seconds | Final seconds |
| --- | ---: | ---: | ---: |
| nql30 | 0.357 | 0.104 | 0.102 |
| nql60 | 2.805 | 0.821 | 0.819 |
| nql90 | 9.043 | 1.433 | 1.471 |
| qssp30 | Timeout | 0.060 | 0.050 |
| qssp60 | Timeout | 0.212 | 0.130 |
| qssp90 | Timeout | 0.432 | 0.388 |
| qssp180 | Timeout | 2.587 | 2.663 |

A [tighter run](results/recovery/tight.tsv) at 1e-8 passed seven of eight
in 35 seconds per model. The largest `nql180` timed out. Its
[60-second repeat](results/recovery/extended.tsv) passed in 17.62 seconds
with primal error 6.93e-11 or less, dual error below 2.8e-12 and relative
gap 7.55e-9 or less. The trial's share rose from 17.5 to 30 seconds.

### Reference objectives

The [subsequent plate study](plates.md) established exact zero optima
for three NQL models and bounded three QSSP optima. The numerical
counts in this report predate those additional checks.

Verification requires a success status, the time limit and the primal,
cone, dual and gap tests. The archive error is a separate column.
[Three external solvers](results/recovery/peers.tsv) used a target of
1e-9 and 15 seconds per model. On `qssp30`, both ECOS and SCS passed and
their objectives differed by less than 7e-10. The jkopt 1e-8 objective
was within 2.9e-8 of both, but differed from the archived value by
1.69e-5 in absolute units. On `nql30`, `nql60` and `nql90`, the jkopt
objectives differed from ECOS by less than 1.6e-8 in absolute units.
ECOS reported near-optimal points on all three. No peer passed the
full 1e-9 audit on those three. Numerical agreement alone cannot establish
the exact optima. All existing reference values remain in use.

### Memory

[Four process measurements](results/recovery/memory.tsv) used
`/usr/bin/time -l` around each standalone harness with a four-second
limit and 1e-6 target. Peak resident memory rose on all four. For
`nql60` it rose from 17.0 to 31.0 MB and for `qssp60` from 38.8 to
43.7 MB. These include the input and process runtime. They do not
measure allocation counts. The sparse factor and block index storage
are the next memory targets. The default feature set is unchanged.

## LP certificates

The [first pass](results/recovery/hsd.tsv) overlapped compilation and
recovered five previously missing proofs. It lost `atlanta-ip_if` at
the three-second deadline. The [repeat without concurrent builds](results/recovery/quiet.tsv)
retained all 50 prior proofs, including `atlanta-ip_if`. The 39
infeasibility and 16 unboundedness certificates brought the total to 55.
The same [60 LP relaxations](results/solver-progress/hsd.tsv) used the
original three- or 30-second limits, two workers and tolerance 1e-4.
A pass requires a certificate accepted by the Rust verifier on the
original LP and agreement with the dataset label. The Lean suite covers
separate examples.

| Recovered model | What changed |
| --- | --- |
| `neos-4408804-prosna_if` | Propagation left 190 of 67,161 rows in the trial. The lifted multipliers separated the full model. |
| `bppc6-02_ub`, `fhnw-schedule-paira200_ub` | Normalizing the ray and recovering common denominators restored exact row cancellation. |
| `graphdraw-opmanager_ub` | A restricted half box and a joint correction supplied a feasible point. A contradiction in that box cannot prove infeasibility. |
| `lr1dr04vc05v17a-t360_ub` | A forward pass distributed transfers in steps of 1/16, preserving earlier balances. The full check includes the inequalities. |

The reduced simplex trials on `30n20b8_ub` and `dws012-02_ub` still
failed to certify a direction. The former also had equality misses in a
diagnostic feasibility solve. On `ns1456591_ub` and `atlanta-ip_ub` the
remaining issue is obtaining a feasible point in the original coordinates.
On `eva1aprime6x6opt_if` the trial still found no separating multiplier
within budget. The [feasible Netlib controls](results/recovery/feasible.tsv)
passed all 154 independent KKT and reference checks. All iteration counts
matched the [prior panel](results/solver-progress/netlib.tsv).

## Fleet scheduling

The [4,136 archived runs](results/recovery/fleet.tsv) used the same
HiGHS optima and previous results as the [prior study](solver-progress.md#fleet-scheduling).
The new solver retained all 3,990 on-time optima and added 22, reaching
4,012. All 2,636 smaller controls passed. Shared-slot cases improved
from 1,081 to 1,101 of 1,200 and the prior holdout from 273 to 275
of 300. Both orders of seed 9243 reached 571 at zero nodes in 42.4
and 21.0 ms. Costs previously stopped at 580 and 590.

After a cutoff the search can spend up to 4,096 more visits on other
load allocations at the same price. A cutoff leaves the lower bound
at that price. Additional probes prefer dense jobs on shared slots.
Subset enumeration now excludes unreachable suffix sums. Repeated
slot intersections and tied minimum prices need fewer scans.

The [fresh comparison](results/recovery/fresh.tsv) used 50 seeds each
starting at 9701, 9801 and 9901 for seven, eight and nine vehicles.
The two MPS orders give 300 timed cases. Both binaries ran in alternating
order. HiGHS ran outside the timed pair. The audit checks the physical
schedule, recomputes its cost and brackets the reference with the
incumbent and lower bound. On-time optima rose from 270 to 272 with
no losses. Both gains were seed 9744. Total cost above the reference
rose from 522 to 526. The sum of reference minus bound fell from
27.83 to 26.83. Remaining time for general search affects the early
incumbents on seeds 9702, 9705 and 9902. The [second pass](results/recovery/repeat.tsv)
again gained both orders of 9744 with no losses. Total excess fell
from 522 to 519 on that pass. The evidence supports a gain in solved
cases. Incumbent cost at timeout remains sensitive to timing.

## Reproduction

Use the [previous build and replay commands](solver-progress.md#reproduction)
with `direct` enabled on both CBLIB binaries and both fleet CLIs.
Use the default features on the HSD trace harness. Keep the limits from
the TSV files. The fleet limit was 250 ms with a 1e-6 target and one
million nodes. Both the fresh comparison and its repeat used the same
seed ranges. For the new conic path and schedules, run

```sh
mise exec -- uv run scripts/compare_cblib.py --direct --method auto \
  --solvers jkopt --time-limit 35 --tolerance 1e-8 \
  --only nql30 nql60 nql90 nql180 qssp30 qssp60 qssp90 qssp180
mise exec -- uv run scripts/compare_cblib.py --direct --method auto \
  --solvers jkopt --time-limit 60 --tolerance 1e-8 --only nql180
mise exec -- uv run scripts/compare_cblib.py --solvers clarabel ecos scs \
  --time-limit 15 --tolerance 1e-9 --only nql30 nql60 nql90 qssp30
for v in 7 8 9
do
  mise exec -- uv run scripts/replay_fleet.py "$old_cli" "$cli" \
    --share-first-pair --shape "$v" "$((v*5))" 12 \
    --fresh-only --fresh "$((9001+100*v))" --count 50
done
```
