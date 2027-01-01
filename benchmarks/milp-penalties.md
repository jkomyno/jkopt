# MILP penalties and conflicting requirements

On the compact panel, jkopt closed `neos17` in **11 of 11** original
runs and **84 of 84** trials with changes to the formulation or order.
The baseline timed out on every one. That moves the original panel from
58 to **59 of 72** supplied checks and from 62 to **63 of 72** audited
checks. Nine models still timed out.

On **3,000 new random models in three orders**, the solver matched
HiGHS in all 9,000 trials. It skipped the LP relaxation 8,985 times.
This comparison includes step costs, linear penalties and systems
without a designated shared variable.

## What the solver uses

A penalty can make an inequality optional. For example, take two
requirements `x + y ≥ 5` and `x − y ≥ 3`. Adding them gives `2x ≥ 8`.
If `x ≤ 3`, at least one penalty must be paid. When a switch is reversed,
paying means setting it to zero. The same argument applies after
reversing a row or changing its positive unit of measure.

The solver uses three calculations, each with a separate stopping rule.

* For [one to three shared coordinates](../src/pdlp/milp/penalties/vertices.rs),
  a private variable pays a step or pays for a continuous shortfall.
  The cost is affine between thresholds, capacity limits and box faces.
  At a threshold a step can only get cheaper. With unit signed normals,
  every vertex lies on a grid of twelfths. The solver compares grid
  prices using integer arithmetic, with explicit range checks. It only
  returns a minimizer that can be represented exactly in binary64.
* For [up to 128 switches](../src/pdlp/milp/penalties/groups.rs) and
  64 continuous coordinates, each conflict gives a set that must
  contain at least one paid switch. A minimum-weight cover gives
  a lower bound. If the proposed payments yield a feasible point
  in every original row, that point attains the bound. Otherwise
  [bound propagation](../src/pdlp/milp/penalties/groups/domain.rs)
  traces the unpaid rows behind each restriction. A contradiction
  supplies another conflict. Small systems also propagate sums of two
  rows. If that stalls, the solver tries adding the most violated row
  at the preceding sum's maximizing corner. Only an outward-rounded
  inequality can exclude a combination. Pinning a coordinate can
  propose a point but can never prove a global conflict.
* For [larger families with a common threshold](../src/pdlp/milp/penalties.rs),
  the solver splits on the smaller side of the sign partition.
  It charges disjoint portions of prices to incompatible rows and
  tracks the next best lower bound outside the chosen branch.
  When two required rows make two other rows incompatible,
  the solver adds the resulting inequality inside that branch alone.
  A restricted optimum can settle the full model only if its checked
  objective meets the outside bound. The general search retains the
  remaining budget when this test fails.

The direct paths use bounded scratch space. The cover search shares
one work limit across repricing calls, with at most 32 further
conflicts. In the second half it tries removing dispensable rows
from each explanation. Every deletion requires a new contradiction
in the original box. Costs are normalized only when the scale is exact.
Additional rows may be omitted from a lower bound. The original model
checks the lifted solution, including duplicate rows and side constraints.
These structural arguments have regression tests. The repository's
Lean replay covers its existing witnesses separately.

## New random models

The [generator](../scripts/check_penalty_shapes.py) plants no optimum.
It varies signs, prices, row scales, duplicates, margins, continuous
capacities and hard coordinate limits. The `signed` suite mixes
one to three shared coordinates with larger common-threshold problems.
It also uses integer intervals away from zero. The `scattered` suite
draws signs independently on four to eight coordinates without
requiring a common variable. HiGHS 1.16.1 solved each original
minimization on one thread with both gap targets set to zero.
These are independent numerical references. Each reordered solution
was checked against the original rows.

Each suite used 1,500 new seeds, the original order, a reversal and
one shuffle. Both jkopt builds received one second and up to 20,000
LP relaxations per solve. Both passed 9,000 of 9,000. The largest
new residual was `4.53e-13`, rounded up.

| 9,000 fresh comparisons | `eea96095` | `a9f0280c` |
| --- | ---: | ---: |
| Completed without an LP | 29 | 8,985 |
| LP relaxations | 58,030 | 288 |
| Simplex pivots | 369,699 | 1,803 |
| Process instructions | 209.20 billion | 177.86 billion |
| Process cycles | 69.66 billion | 56.28 billion |
| Total solver time | 3.309 s | 0.257 s |
| Time including process startup and I/O | 42.19 s | 39.01 s |
| Rust allocation requests | 5,610,291 | 45,454 |
| Bytes requested | 1,194,542,925 | 7,951,125 |
| Largest peak live allocation | 198,493 B | 118,321 B |

All 4,500 [signed trials](results/milp/penalties/irregular/new-signed.tsv)
and 4,485 of 4,500 [scattered trials](results/milp/penalties/irregular/new-scattered.tsv)
finished without an LP. Six scattered models account for the remaining
15 trials. No trial used more LPs or pivots. Instructions rose in 23,
solver time in 15 and whole-process time in 1,446. These very short
solves make process costs a large fraction of elapsed time.

The [heap replay](../scripts/measure_penalty_heap.py) regenerates
the same input and rejects a different status, objective, bound,
LP count or pivot count. Two passes returned identical counts.
No pair increased allocations, total bytes or peak live memory.
In 6,282 trials only one allocation was needed. Counts exclude
parsing and include the returned point.

### Development controls

The [first 1,000 irregular trials](results/milp/penalties/irregular/early.tsv)
all passed but pivots rose from 24,168 to 27,470. A cheaper cover
sometimes missed a contradiction and led to extra branching.
That observation motivated the bound explanations and the additional
suite without a common threshold. On the final build the 1,000
development models and 500 scattered models in three orders all
solved without LPs. Their 4,500 results are separate from the
9,000 fresh trials above.

## One LP per solve

The [eight structured families](../scripts/check_penalties.py)
exercise different mechanisms. Four small families use a grid
enumeration as the reference. Their constraint normals have only
unit or zero minors. Four larger families have a constructed lower
bound from disjoint groups and a point that attains the bound.
They test recognition under changes of representation. The random
models above test performance without that construction.

| Structured controls | Trials | Earlier passes | New passes |
| --- | ---: | ---: | ---: |
| 960 models, three orders | 2,880 | 57 | 2,880 |
| 64 models, 21 forms, two orders | 2,688 | 126 | 2,688 |
| 1,920 more models, three orders | 5,760 | 129 | 5,760 |
| Final 384 models, three orders | 1,152 | 30 | 1,152 |
| Total | 12,480 | 342 | 12,480 |

Every new result used zero LPs. Instructions fell 19.01% in total
and rose in 443 trials. With a 10,000-LP limit on the first 2,880
trials, both builds passed every check. LPs fell from 27,948 to zero
and solver time from 5.44 to 0.18 seconds. On the 4,224 matched
allocation trials across both budgets, requests fell from 4,079,672
to 19,361 and bytes requested from 1.63 GB to 6.36 MB.

## Public controls

The sample passed **2,280 of 2,280 audited checks** and 2,185 of
2,280 supplied checks. That is 95 trials per model across 86 distinct
combinations of formulation and order. The
[reference discrepancy](milp-sample.md#why-the-scores-differ) on
`ic97_potential` still accounts for every rejection.
The [final comparison](results/milp/penalties/final-sample.tsv)
and its 21 formulation runs agreed on status, bound, objective,
LPs and pivots across 576 pairs. Process instructions rose 0.11%,
cycles 0.44% and solve time 0.47%. An earlier signed `timtab1`
trial timed out in the baseline. In
[five further pairs](results/milp/penalties/repeat-timtab-signed.tsv)
both builds used 8,334 LPs and 168,142 pivots in 0.38 to 0.40 seconds.
We attribute no coverage gain to that timeout.

Across [five original compact rounds](results/milp/penalties/compact-original.tsv),
[three repeats](results/milp/penalties/repeat-compact-full.tsv) and
[three final rounds](results/milp/penalties/final-compact.tsv),
`neos17` closed at 0.1500025774225774. Nine models timed out
in every round. All 99 of those pairs tied on incumbent cost.
Bounds were stronger 39 times, weaker 25 times and within `1e-8`
35 times. At [64 LPs](results/milp/penalties/final-short.tsv),
only `neos17` changed its cost, bound or pivot count in the final
216 pairs. Each of its three orders gave a cheaper feasible point
and a stronger bound with fewer pivots.

### Changes to the formulation

The 84 `neos17` trials use 21 forms and four orders per form.
All 84 closed within one second, compared with zero earlier.
Pivots fell from 7,669,531 to 1,661,917 and process instructions
fell 72.90%. Median solver time fell from the one-second limit to
0.260 seconds. The first feasible point arrived later, with median
time rising from 0.73 to 3.03 ms. Twelve layouts used more LPs.
The repeated, related inputs test sensitivity to formulation
and ordering. They count as one public model.

A separate comparison of `8eddda74` with `fb309941` isolates the
conditional inequalities. Passes rose from 65 to 67 out of 67.
Pivots fell 18.84% and instructions fell 18.06%. Seventeen solves
took longer. On the 24 allocation trials for that comparison,
pivots rose 9.02% and the sum of peak live bytes rose 3.89%.
Ten calls used more allocations. The branch-specific inequalities
can trade a more expensive relaxation for a smaller search tree.

After `28851c1b` started releasing cut storage while building
the LP, the [repeat](results/milp/penalties/heap-repeat-short-compact.tsv)
no longer showed the three small peak increases seen earlier
on the compact panel. The final 288 sample and compact comparisons
at 64 LPs had no increases in allocation requests, bytes requested
or peak live bytes. At [4,096 LPs](results/milp/penalties/heap-final-closed.tsv),
the three `neos17` solves closed in 4,351 combined LPs, compared
with three exhausted budgets. Allocation requests fell 80.40%
and the largest peak fell from 3.28 to 2.57 MB.

## Reproduction

The January 1 measurements used one M5 Pro CPU thread per solve,
release builds with `direct` and tolerance `1e-8`. These solves used
no GPU. Timed runs alternated the order of the executables.
Process counters include startup, parsing and output. Solver time
excludes parsing and output. The heap probe uses an LP cap without
a wall-clock limit, and every recorded allocation table was reproduced
byte for byte. Timings can vary with other workloads on the host.

Use the [build and replay instructions](milp-windings.md#reproduce-the-comparison)
with the [run manifest](results/milp/penalties/runs.tsv).
The [binary hashes](results/milp/penalties/binaries.sha256),
[pass counts](results/milp/penalties/passes.tsv) and
[allocation changes](results/milp/penalties/allocations.tsv)
identify the stages. Most comparisons start at `eea96095`.
The initial controls end at `fb309941`, the repeats at `28851c1b`
and the final controls at `a9f0280c`.

The [independent trials](results/milp/penalties/irregular/runs.tsv)
use the current runner with those saved revisions. The early table
predates the addition of process counters. Build `0` is
the candidate and build `1` is the baseline. To repeat one comparison,
set `BIN` and `OUT` as in the build instructions.

```sh
mise exec -- uv run scripts/check_penalty_shapes.py \
  "$BIN/a9f0280c/jkopt" "$BIN/eea96095/jkopt" \
  --suite scattered --seed 64130517 --count 1500 \
  --orders original reverse 4289017 --nodes 20000 > "$OUT/scattered.tsv"
mise exec -- uv run scripts/measure_penalty_heap.py \
  "$BIN/a9f0280c/jkopt-heap" --baseline "$BIN/eea96095/jkopt-heap" \
  --trials "$OUT/scattered.tsv" > "$OUT/heap-scattered.tsv"
mise exec -- uv run scripts/test_check_penalties.py
mise run bench-test
```
