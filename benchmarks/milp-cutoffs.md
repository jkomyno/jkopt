# Avoiding timetable pivots and unnecessary shift relaxations

The [sample comparisons](#public-milps) reached
**24/24 audited and 23/24 supplied** in all 60 passes. The
[reference discrepancy](milp-sample.md#why-the-scores-differ)
concerns the integer optimum of `ic97_potential`. The solver returned
3,942 throughout. Each pass contains 17 optima and seven infeasibility
decisions. Both builds in each pair used the same `1e-8` checks.

## Three changes

* During timetable pricing, the first ratio pass suggests a
  multiplier for a violated row. The [basis code](../src/pdlp/milp/tension/circuit/proof/basis.rs)
  checks that proposal with integer arithmetic. It accounts for every
  residual coefficient at the least favorable endpoint of its box.
  If that bound rules out improvement, the search skips the second
  pass and the pivot. Otherwise it continues with the usual choice
  of pivot. Each child reuses the storage for pending inverse updates.
  A short list of recently inspected cuts fits on the stack.
* The [shift scheduler](../src/pdlp/milp/neighborhood/project/calendar.rs)
  tracks the completion times of active jobs in four machine words.
  It clears a bit only when the last simultaneous completion is
  removed. After an infeasible subset, it keeps the choices that
  cannot change and the cost and load they already contribute.
  The work limit still charges rejected prefixes.
* The [simplex factorization](../src/pdlp/simplex/factor.rs)
  groups sparse loads when a factor averages at least eight entries
  per column. On sparser factors, processing entries individually
  avoids extra loop work. Both loops perform the updates in the
  same order.

## Public MILPs

The [first comparison](results/milp/cutoffs/runs.tsv) used `2c989a31`
and `19158f3f`. The [second](results/milp/large-loads/runs.tsv)
compared the same baseline with `aa26f004` after fixing the large
load case below. Each comparison used three passes each of original,
reversed and shuffled order, plus one pass in each of 21 forms.
The two sets used different shuffles. The forms change signs, offsets,
prices, slack variables, copies and combinations of these.

| Sample, 720 pairs per comparison | Supplied, each | Audited, each | LPs, each | Pivots before → after | CPU instructions before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [First](results/milp/cutoffs/passes.tsv) | 690 | 720 | 251,555 | 5,200,782 → 5,098,281 | 611.34 → 603.50 billion | 29.050 → 27.958 |
| [Second](results/milp/large-loads/passes.tsv) | 690 | 720 | 252,882 | 5,492,688 → 5,388,269 | 627.56 → 619.69 billion | 29.947 → 28.916 |

Status, cost, bound, residual and number of LPs agreed in every
pair. All 60 `timtab1` trials used fewer pivots. No other sample
model changed its pivot count. On the final comparison solve time
fell 3.44% and CPU cycles fell 3.36%. The slowest solve took
353.26 ms. There were 371 individual time increases and 369
instruction increases. The largest total time saving came from
`csched007`, down from 5.44 to 4.59 seconds over 30 solves.

Both [first](results/milp/cutoffs/compact.tsv) and
[second](results/milp/large-loads/compact.tsv) compact panels
retained 59/72 supplied and 63/72 audited in each of three rounds.
Nine models still timed out each round. At the deadline the first
run had six stronger bounds, nine weaker and 12 ties at `1e-8`,
with better feasible costs twice on `gmu-35-50`. The second had
eight stronger bounds, ten weaker and nine ties, with unchanged
incumbent costs. **Every interrupted pair matched at equal LP limits.**
Replaying every distinct LP count from both sides gave 50 pairs
in the first run and 48 in the second.

At [64 LPs](results/milp/large-loads/short.tsv) 174 of 216 audited
checks passed. All [three orders of `neos17`](results/milp/large-loads/closed.tsv)
closed at 4,096 LPs. The 219 pairs had equal objectives, bounds and
residuals. Pivots fell from 243,253 to 243,223.

## Timetables

The [timetable trials](results/milp/cutoffs/runs.tsv) compare
`2c989a31` with `19158f3f` on related models and repeated budgets.
Only the 480 tiny and grid trials have independent exhaustive
optima. For larger generated networks and changed fares, a pass
requires a checked schedule, a closed numerical gap and a finish
within one second. All 1,362 pairs had the same feasible cost and
residual. The [earlier set](milp-durations.md#stronger-bounds-before-a-pivot)
rose from 860 to 864 passes in 1,140 trials. Both builds passed
189 of 222 additional trials.

| Budget | Pairs | Passes before → after | LPs before → after | Pivots before → after | Instructions | Solve time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fixed LP limits | 378 | 172 → 172 | 1,502,017 → 1,502,017 | 29,069,544 → 28,470,974 | −0.68% | −2.35% |
| 120,000 pivots | 126 | 55 → 57 | 543,014 → 552,209 | 10,096,489 → 10,054,643 | +0.62% | −0.97% |
| One second alone | 858 | 822 → 824 | 3,835,181 → 3,840,661 | 72,171,658 → 70,741,068 | −0.51% | −1.21% |

At fixed LP limits all bounds matched and each solve used fewer
instructions. At the pivot cap ten bounds improved, including two
finishes on the same [generated network](results/milp/cutoffs/pivots-networks.tsv).
The added LPs cost CPU instructions. Under the time limit alone,
one bound weakened and a [different network](results/milp/cutoffs/transfer-networks.tsv)
finished in two more trials. At all six [matched LP counts](results/milp/cutoffs/replay.tsv)
both builds returned the same status, point cost and bound. The
newer build used fewer pivots each time. There were still 206 LP
limits, 69 pivot limits and 34 timeouts.

## Long jobs and large loads

[Independent load profiles](../scripts/check_shift_windows.py)
track how much capacity remains occupied in each slot that a future
job can still use. The generator crosses 64-slot boundaries, includes
jobs finishing together and tests both cumulative and direct constraints.

One of the 864 trials in the [first schedule study](results/milp/cutoffs/jobs-span-prices.tsv)
failed on both earlier builds. The model `shift_windows-spanning-6518802`
uses a capacity of 131,072. Its two job sizes add to that capacity.
The exact scheduler rejected coefficients above 65,536. With
transferred prices and a large LP budget, the general search found
cost 13 but could only bound it at 12.9999686871. It stopped with a
numerical error. At 64 LPs the old solver took a different path
and passed.

[Exact substitution](../src/pdlp/milp/neighborhood/project/small.rs)
now permits integral coefficients and offsets up to 2¹⁹ in
magnitude. With unit pivots, 20,000 products of two such values
plus the original side stay below 2⁵³. Each substitution checks
the result before using it again. [Resource pricing](../src/pdlp/milp/neighborhood/project/calendar/bound.rs)
still limits the projected capacity to 131,072. The final plan
must satisfy every original row.

| Timed schedule pairs, `19158f3f` → `aa26f004` | Passes | LPs | Pivots | Instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| All [1,656 trials](results/milp/large-loads/passes.tsv) | 1,655 → 1,656 | 273 → 0 | 57,943 → 0 | −8.50% | 1.065 → 0.788 |
| Subset of 792 fresh trials | 792 → 792 | 200 → 0 | 39,483 → 0 | −11.74% | 0.630 → 0.426 |

The fix removed all 164 searches that needed relaxations. The
largest residual was below 1.43 × 10⁻¹⁴. In 720 individual pairs the
new solve took longer. Starting the process, reading the file
and reporting the answer contribute to instruction counts on
these short solves.

## Memory and continuous controls

The [first heap comparison](results/milp/cutoffs/allocations.tsv)
covers 1,277 pairs. Twelve timetable trials each saved one
allocation and 672 total bytes. No pair used more requests, total
bytes or peak live memory. On the [1,656 schedule probes](results/milp/large-loads/allocations.tsv)
at 64 LPs the large load fix cut allocation requests from 547,949 to
287,684, total bytes from 606,456,177 to 456,944,822 and maximum
live bytes from 1,483,757 to 428,130. All counts either held or
fell for each input. Both builds passed every check at this limit.
The old build used 53,817 pivots, fewer than in its timed comparison.

Four paired rounds of 91 Netlib LPs and two of 138 Maros–Mészáros
QPs compared `2c989a31` and `19158f3f`. All primal, dual and gap
checks passed on both builds with identical results. Six QPs
still missed the published objective tolerance. Explicit simplex
used fewer instructions in total, with a higher median on one of
91 LPs. Nine LPs had a higher median time. [All 91 heap records](results/milp/cutoffs/controls/heap-after.tsv)
matched the baseline byte for byte.

| Method | Reference passes per round | Seconds before → after | Instructions |
| --- | ---: | ---: | ---: |
| [Simplex](results/milp/cutoffs/controls/final-simplex.tsv) | 91/91 | 38.799 → 38.396 | −1.26% |
| [Automatic LP](results/milp/cutoffs/controls/final-auto.tsv) | 91/91 | 10.320 → 10.269 | −0.34% |
| [QP](results/milp/cutoffs/controls/maros.tsv) | 132/138 | 2.991 → 3.000 | Unmeasured |

## Reproduce

The January 2 comparisons used one Apple M5 Pro CPU thread,
binary64, release builds with `direct` and no GPU. MILPs had
a one-second limit and `1e-8` tolerance. LP and QP controls used
ten seconds and tolerances of `1e-8` and `1e-6` respectively.
Allocation probes ran twice at fixed LP caps without a clock limit.
Every heap table repeated byte for byte. CPU counters include process
startup and I/O. Solve time excludes parsing and printing.

Use the [build and run instructions](milp-windings.md#reproduce-the-comparison)
with the [first](results/milp/cutoffs/binaries.sha256) and
[second](results/milp/large-loads/binaries.sha256) build hashes.
The [first](results/milp/cutoffs/runs.tsv) and [second](results/milp/large-loads/runs.tsv)
manifests record every option set and revision pair. For the six
timetable replays, generate the same cases with [check_timetables.py](../scripts/check_timetables.py)
and use the archived `limit` as `--node-limit` with `--time-limit 10`.
For the [continuous builds](results/milp/cutoffs/controls/binaries.sha256)
use the [LP and QP commands](milp-throughput.md#reproduce-the-follow-up).
Run `mise run bench-test` to recount the saved comparisons.
