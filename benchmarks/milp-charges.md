# Moving prices across MILP balance equations

Changing which variables carry the costs can hide an easy problem.
Consider a model with a row `x + y = 8` and an objective `3x`. An
equivalent objective is `5x + 2y − 16`. Both price every feasible
assignment the same way. A solver looking for a zero-cost `y` can
take a much longer route on the second model.

On the 24-model sample, the new solver passed **1,056 of 1,056**
audited checks across 44 trials per model. The previous solver passed
519. The supplied checks rose from 475 to 1,012. All 44 differences
between scores are on [`ic97_potential`](milp-sample.md#why-the-scores-differ).
An independent integer proof gives 3,942. Both scores use the same
solve, and the original references and tolerances stay in place.

The [main comparison](results/milp/charges/runs.tsv) uses [release
binaries](results/milp/charges/binaries.sha256) `6e1da9f5` and
`32ab8259` on an M5 Pro on December 31, 2026. Each CLI used `direct`,
one CPU thread, one second per model, tolerance `1e-8` and the listed
LP limits. Execution order alternated within each table. Solve time
excludes parsing and export. Instruction counts cover the process.
Times include normal variation on a shared machine.

## Rewriting the objective

For an equality `a·x = b` the generator adds `w(a·x − b)` to the
objective, including its constant. It shuffles equations, attempts
roughly two thirds and chooses `w` from `−4, −2, −1, 0.5, 1, 2`.
Every accepted change must be exact in decimal and after conversion
to binary64. The checker uses rational arithmetic on the parsed
coefficients to undo the transfers and check the original rows. It
also verifies returned points in the original coordinates.

The solver receives the rewritten MPS file without the list of
multipliers. `prices` changes costs and order. `mixed-prices` also
changes signs and units, splits and duplicates rows, adds slacks,
shifts or reverses choices and introduces cost and copy columns.
See [the earlier copy tests](milp-copies.md) for those changes.
The `repriced` field counts accepted transfers. Some models have
no eligible equalities.

| 24-model sample | Pairs | Supplied, before → after | Audited, before → after | Total solve seconds |
| --- | ---: | ---: | ---: | ---: |
| Transfers and permutations | 528 | 253 → 506 | 275 → 528 | 279.45 → 32.65 |
| Combined changes | 528 | 222 → 506 | 244 → 528 | 292.71 → 33.37 |
| Both | 1,056 | 475 → 1,012 | 519 → 1,056 | 572.15 → 66.02 |

Of these, 770 trials changed at least one price. Audited checks on
that group rose from 233 to 770. Both builds passed the other 286.
The first seven orders guided development. Twelve more checked
changes during development. Three [fresh orders](results/milp/charges/holdout-prices.tsv)
and their [combined rewrites](results/milp/charges/holdout-mixed-prices.tsv)
were first tested after freezing the solver. These last 144 paired
trials went from 72 to 144 audited checks and 76.56 to 9.09 seconds.
These are different presentations of the same 24 models.

The new build returned 748 optima and 308 infeasibility decisions.
The previous build had 534 timeouts and three numerical errors on
`neos-480878`. The maximum primal residual on returned points fell
from `3.44e-9` to `1.74e-9`, rounded up. The longest new solve took
532 ms.

| Work on all 1,056 trials | Before | After | Pairs using more |
| --- | ---: | ---: | ---: |
| LP solves | 3,042,288 | 415,311 | 47 |
| Pivots | 50,289,821 | 8,321,598 | 53 |
| Process instructions, billions | 10,593.34 | 1,308.34 | 282 |
| Solve seconds | 572.15 | 66.02 | 279 |

`timtab1` accounts for 7,899,738 of the remaining pivots. It used
4,121,381 before, when all 44 attempts timed out. Its total solve
time fell from 44.02 to 20.12 seconds. `qnet1` went from 34 to 44
audited passes and from 826,798 to 370,118 pivots. `dell` finished
all 44 trials in both builds, with total time rising from 496 to
522 ms. `markshare2`, `graphdraw-domain`, `prod1` and `csched007`
each gained 44 passes with zero LP solves.

## Wider and repeated tests

On all 72 public models, the [plain transfers](results/milp/charges/wide-prices.tsv)
and [combined changes](results/milp/charges/wide-mixed-prices.tsv)
use order `823709`. Each row of the table has 72 pairs. The last two
keep the one-second limit and also cap the number of LP solves.

| Changes | Supplied, before → after | Audited, before → after | Total solve seconds |
| --- | ---: | ---: | ---: |
| Transfers | 22 → 48 | 25 → 51 | 48.95 → 23.72 |
| Combined | 18 → 46 | 21 → 49 | 52.60 → 25.66 |
| Transfers, 64 LPs | 18 → 44 | 21 → 47 | 6.00 → 3.87 |
| Combined, 64 LPs | 14 → 43 | 17 → 46 | 8.62 → 4.44 |

The first two rows had 100 trials with transfers. On those, audited
checks rose from 18 to 72. Both builds passed 28 of the other 44.
Timeouts fell from 97 to 44. A numerical error on `glass4` became an
optimum. The maximum primal residual rose from `2.51e-9` to `9.97e-9`,
rounded up. The score differences on this panel are `ic97_potential`,
`neos-3754480-nidda` and `supportcase26`.

Among the 44 common timeouts, the incumbent improved on `supportcase20`
and worsened on `neos-4954672-berkel`. Seven bounds improved and
nine weakened. These comparisons treat a missing value as worse than
a finite value and use absolute and relative tolerances of `1e-8`.

At 64 LPs the new solver stopped at that cap 50 times. Both builds
returned one numerical error on `sp98ir`. Of the 50 shared stops,
four incumbents and four bounds improved on `timtab1` and `timtab1CUTS`.
One bound disappeared on `aligninq`. A later correction to this
case is described below.

## Previous forms as controls

The [earlier forms](milp-placements.md#sample-and-wider-controls)
do not deliberately move prices across equalities. The pass counts
below held in both builds.

| Controls | Pairs | Supplied | Audited | Total solve seconds |
| --- | ---: | ---: | ---: | ---: |
| Sample, 49 trials per model | 1,176 | 1,127 | 1,176 | 69.78 → 69.90 |
| Sample, four extra rewrites per model | 96 | 92 | 96 | 6.14 → 6.16 |
| Wider panel, five rounds | 360 | 280 | 300 | 75.27 → 75.29 |
| Wider panel, 64 LPs | 72 | 51 | 55 | 2.71 → 2.69 |
| Wider panel, mixed shifts | 72 | 56 | 60 | 16.18 → 16.13 |
| Wider panel, mixed copies | 72 | 53 | 57 | 18.04 → 18.07 |

All 1,272 sample comparisons matched on status, cost, bound, residual
and counts of LPs and pivots. Solve time rose 0.17% and instructions
rose 0.02%. The five wider rounds had identical incumbents. Twelve
bounds strengthened and nine weakened beyond the comparison tolerance.
At 64 LPs every result matched except the pivot count on `neos-1396125`,
which fell from 23,455 to 22,174. Short internal search limits can
affect the work even under a fixed LP cap.

Mixed shifts had a better incumbent once and two stronger and four
weaker bounds. The two builds timed out on the same 14 mixed copies
and both reported a numerical error on `sp98ir`. One incumbent was
worse on `ran14x18-disj-8`. Four bounds improved and four worsened.
Two models that finished [in the previous study](milp-placements.md#sample-and-wider-controls)
timed out in both builds, `timtab1` and `bppc8-02`. These trials
overlapped other work on the machine.

## Keeping a bound before the first point

The [six-order replay](results/milp/charges/bfpost-align64.tsv)
compares `32ab8259` to `099fb01d`. All six searches stopped at 64 LPs
and only three had feasible points. The earlier solver retained bounds
on just those three. The new one kept all six, including 2,664.37 on
order `823709`. It checks finite bounds against any available points
in both searches and discards results from failed reconstructions.

Across the six replays, the [original](results/milp/charges/bfpost-standard.tsv)
and [rewritten sample](results/milp/charges/bfpost-rewritten.tsv) and
the [wider repeat](results/milp/charges/bfpost-combined.tsv), both builds
passed 118 of 150 audited checks. The number of LPs held at 30,495.
Pivots rose from 682,854 to 683,532. The wider repeat kept the new
bound and found a better incumbent on `tr12-30`.

## Generated models

The [one-LP tests](results/milp/charges/passes.tsv) use independent
references on 608 generated models. Each gets two orders in each
of the two forms. Both builds use the same starting data, time
limit and LP cap. Transfers succeeded on 2,144 of the 2,432 trials.
The other 288 passed in both builds.

| Generated trials | Pairs | Verified before → after | LP solves | Pivots | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Transfers and permutations | 1,216 | 284 → 899 | 994 → 338 | 836,500 → 52,119 | 7.029 → 0.542 |
| Combined changes | 1,216 | 273 → 930 | 994 → 293 | 506,929 → 51,022 | 8.802 → 0.649 |
| Both | 2,432 | 557 → 1,829 | 1,988 → 631 | 1,343,429 → 103,141 | 15.832 → 1.192 |

All 557 earlier passes held. Each of the 1,272 gains reached the
reference optimum from a previous LP limit. The remaining 603 hit
the LP limit again. Process instructions fell from 401.77 billion to
71.53 billion, with increases on 736 pairs. Time rose on 613.

Fourteen families passed every trial. They cover allocations, partitions,
renewals, cycles, dependencies, two forms of continuous placement,
terminals, job starts, transport, branches, shifts, limits and sequences.
The six incomplete families show where transferring costs still requires
additional search.

| Family | Verified before | Verified after | Pairs |
| --- | ---: | ---: | ---: |
| Single inventory paths | 0 | 24 | 128 |
| Shared production | 0 | 3 | 128 |
| Reserve decisions | 0 | 3 | 64 |
| Delivery schedules | 28 | 33 | 256 |
| Group costs | 4 | 37 | 96 |
| Selections | 34 | 65 | 96 |

## Allocation counts

The [probe](harnesses/milp_heap.rs) counts heap requests during
the solve. It excludes parsing and uses one thread without a time
limit. Total MB sums all requested bytes, including memory later
freed. Peak bytes give the largest amount live at once in any
single solve. Each of the [53 complete tables](results/milp/charges/allocations.tsv)
reproduced byte for byte in a second run.

| Panel | Pairs | Requests, before → after | Total MB | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| Placement check alone | 264 | 1,040,769 → 1,040,744 | 1,380.50 → 1,380.44 | 18,014,136 → 18,014,136 |
| Same controls after price recovery | 264 | 1,040,744 → 1,040,442 | 1,380.44 → 1,376.99 | 18,014,136 → 18,014,136 |
| Sample, both rewrites at 16 LPs | 96 | 1,574,132 → 154,592 | 6,657.56 → 309.85 | 170,568,394 → 18,171,044 |
| Wider panel, transfers at 64 LPs | 72 | 1,978,367 → 898,783 | 4,408.39 → 1,761.92 | 54,902,386 → 13,579,773 |
| Generated, both rewrites at one LP | 1,216 | 1,501,267 → 411,590 | 6,036.39 → 198.00 | 3,204,660 → 753,856 |

The first row compares `406e743a` to `6e1da9f5`. Checking that
enough equations could cover the switches before building placement
state recovered all [11 increases](milp-placements.md#allocation-counts)
and saved 61,024 bytes. The next row starts at `6e1da9f5` and
ends at `32ab8259`, as do all remaining rows. Forty-three controls
used less memory, seven had lower peaks and none increased. All three
builds agreed on statuses, costs, bounds, residuals, 49,122 LP solves
and 1,110,613 pivots.

The rewritten sample had seven increases in request count, six in
bytes and seven in peak memory. The six byte increases were on `dell`
and `qnet1`. Wider transfers had 16, 16 and two increases respectively,
and the generated models had 319, 316 and three. Earlier exits account
for some of the savings. Optimal and infeasible results rose from
40 to 88 on the sample, 21 to 47 on the wider panel and 283 to 917
on generated models.

The wider combined rewrite has no complete heap table. Both probes
returned a numerical error on `sp98ir` even at one LP. At 64 LPs
the earlier probe also failed on `neos-3627168-kasai`. The
[timed](results/milp/charges/wide-mixed-prices.tsv) and
[64-LP](results/milp/charges/fixed-mixed-prices.tsv) CLI results
include every model.

## Recovering sparse costs

The [solver](../src/pdlp/milp/units/charges.rs) looks for an equality
where most columns carry a nonzero price with a short significand.
Only then does it count how many equations touch each column. It
tries the current model first and shares the remaining time, LP and
pivot budgets across attempts.

* In a column belonging to only one remaining equation, dividing
  its price by its coefficient proposes a multiplier. Try integer
  columns first, then all eligible columns. Count a strict majority
  by cancelling pairs of unequal votes and checking the survivor.
  No vote array is needed.
* If only two columns vote and one is fixed at zero, try the midpoint.
  If a network has no leaves, setting one multiplier to zero can expose
  new ones. The choice of multiplier only affects which costs go away.
* Require exact coefficient updates. Accumulate any low bits of the
  constant separately until opposite charges can cancel. Reject an
  inexact final sum, an increase or tie in the number of priced
  columns, or more than 1,048,576 equation terms visited. The original
  model remains available throughout.
* A repriced objective can conceal row orientation, a free price column
  or a private slack. Try recognition before projection. If every
  integer cost disappears, a fresh tree can use recovered orientations
  and keep the original objective. This requires an unused search
  budget and no existing point or saved branching information.

[Production paths](../src/pdlp/milp/planning.rs) can admit negative
shipping prices if opposite arcs still have nonnegative combined
cost and setup charges are nonnegative. The pricing LP sees only
the extra cost above each path minimum. The bound uses full path
costs and shared slot charges. Production,
[ordered transitions](../src/pdlp/milp/ordered/transitions/read.rs) and
[small budgets](../src/pdlp/milp/eliminate.rs) share an exact power
of two as a price unit when the scaled coefficients fit.

An exact change of costs can change the price of an approximate point
by the weighted row residuals. After projection the solver may try
one small adjustment in a continuous coordinate. The bound stays fixed.
It checks integrality, original bounds and rows, the recomputed cost
and its distance to the prior cost and optimal bound. Failed checks
cannot certify an optimum.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/charges/runs.tsv`. Use the same
current scripts on both builds. The [binary hashes](results/milp/charges/binaries.sha256),
[solver counts](results/milp/charges/passes.tsv) and
[allocation changes](results/milp/charges/allocations.tsv)
identify the expected inputs and results.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_milp_forms test_compare_known_milp
mise run bench-test
```
