# Fixed fees and recourse

A demand can use several primary routes. Each active route incurs
a fee. The amount sent on some routes determines a second flow.
That flow must choose a single branch. Primary and response flows
can share capacity limits and usage charges. A charge is the
maximum of several affine functions of the loads.

## Independent comparison

The [input catalogue](recourse.tsv) pins each original MPS by its
SHA-256 digest and records the objective from HiGHS 1.16.1. The
[reference solver](../scripts/compare_known_milp.py) uses one
thread, zero absolute and relative MIP gaps and `1e-10` primal,
dual and MIP feasibility tolerances. The optima are numerical.
The comparison never passes these objectives to jkopt.

- `recourse-sample` has 3,200 development cases. The original
  [generator](../scripts/check_recourse.py) supplied 640 ordinary
  models and 640 with a capacity limit on the cheapest primary
  route. Another 12 families have 160 models each. They vary fees,
  tariffs, route conflicts and the number of demands that can
  benefit from splitting.
- `recourse-holdout` has 32 new seeds in each of those 14 families
  and 48 seeds in each of four additional families. These 640
  inputs were fixed before testing the revised solver on them.
  The extra cases move the first tariff change earlier, tilt the
  marginal prices of individual routes, let one tariff plane
  overtake an intermediate plane, or send an entire demand
  through a secondary branch regardless of its primary route.
- `recourse-stress` has 48 cases for each of ten additional
  families. They can change the relative costs of routes between
  tariff tiers, skip a tier, or introduce additional cost planes.
  Other cases add response fees, remove some primary fees, constrain
  a small fraction of a load or combine several of these changes.
- `recourse-validation` uses 80 further seeds in each of those ten
  families. The 800 cases and their independent objective values
  were fixed before testing jkopt on this group. No trial depends
  on the result of an earlier solve.

The [reader](../scripts/check_recourse_sample.py) rebuilds the MPS
from the family and seed. It verifies the digest before the
[runner](../scripts/check_milp_forms.py) creates an alternative
formulation. Returned points must pass checks on the rewritten
model and in original coordinates.

## Shared charges

The [reader](../src/pdlp/milp/recourse/read.rs) identifies balances,
switches, response flows and affine charges from the rows. A switch
can open at either binary value. Equalities can move costs between
columns. A branch fee can make an otherwise attractive response
expensive. These choices must agree in the original problem.

1. Use a sparse LP to suggest weights for combining tariff planes
   and pricing capacities. Rebuild the [lower bound](../src/pdlp/milp/recourse/prices.rs)
   from the input, using integer weights and rounding coefficients
   down. The proof does not depend on optimal LP multipliers.
2. Charge each paid route set once. Start with its cheapest
   marginal rate. Use the remaining budget to restrict the amounts
   that could profitably move to the other routes. Reject unavoidable
   overloads before recomputing prices.
3. Check splits where two charges meet or a capacity becomes tight.
   The [interval search](../src/pdlp/milp/recourse/boxes.rs) keeps
   the shared endpoint in both children so even nonrepresentable
   volumes remain covered. Two separate bounds can be added only
   when their costs are disjoint.
4. With [free primary routes](../src/pdlp/milp/recourse/free.rs),
   the pricing LP's row multipliers can also suggest a feasible
   routing. If two active routes are incompatible, try excluding
   each in turn. Recompute the bound for each surviving child.

The solver checks the recovered solution against the original rows.
An interrupted search can keep a feasible point and a valid bound
without closing the gap. Lean replay does not cover this structural
argument.

## Paired results

All comparisons used one CPU thread on an Apple M5 Pro. Each timed
solve had one second and up to 128 LPs on the generated cases.
The first two comparisons use four layouts per development and
holdout case. They use the original order, reverse order, signed
copies and a combination of rewrites with transferred prices.
The third includes the same cases plus two layouts each for stress
and validation. Rows overlap across comparisons.

| Revisions | Passes before → after | LPs | Pivots | Solve seconds |
| --- | ---: | ---: | ---: | ---: |
| `4c280591` → `bac0b33e` | 15,331 → 15,349 | 213,510 → 130,979 | 3,515,141 → 2,903,455 | 28.30 → 23.55 |
| `bac0b33e` → `aaab9952` | 15,349 → 15,360 | 130,979 → 14,266 | 2,903,455 → 170,017 | 21.72 → 6.15 |
| `aaab9952` → `d373b410` | 17,886 → 17,920 | 80,414 → 4,526 | 808,995 → 82,783 | 49.26 → 6.94 |

The last comparison saved 69.41% of process instructions. In 8,013
pairs the new build used more instructions, in 10,211 it took
longer and in four it solved more LPs. The savings came mainly
from avoiding large searches. Of the 17,920 optima, 13,949 needed
no LP, 3,881 needed one and 90 needed more. The largest residual
was below `2e-12`.

On the 800 fresh inputs in [original order](results/milp/recourse/planes-validation-ordered.tsv)
and [rewritten form](results/milp/recourse/planes-validation-mixed-prices.tsv),
passes rose from 1,574 to 1,600. LPs fell from 41,446 to 833,
pivots from 407,796 to 14,450 and solve time from 26.84 to 1.03
seconds. Six validation trials still needed more than one LP.

### Allocation checks

The [heap probe](harnesses/milp_heap.rs) used one LP and no clock.
Each of the 79 tables reproduced byte for byte on a second run.
All three comparisons include 63 layouts of `neos-480878`. The
first uses original and copied generated inputs. The later two
use original and combined rewrites. The last includes stress and
validation.

| Candidate | Pairs | Optima before → after | Requests | Requested bytes |
| --- | ---: | ---: | ---: | ---: |
| `bac0b33e` | 7,743 | 5,843 → 7,390 | 1,609,023 → 1,107,086 | 903,579,994 → 642,274,386 |
| `aaab9952` | 7,743 | 3,758 → 7,382 | 6,561,566 → 1,336,135 | 6,060,943,704 → 778,876,522 |
| `d373b410` | 10,303 | 8,299 → 10,255 | 2,354,107 → 1,596,186 | 1,295,897,442 → 910,217,523 |

In the final comparison both solvers stopped at the LP limit
48 times. The worst peak fell from 3,787,502 to 3,784,942 bytes.
There were [400 increases in requests](results/milp/recourse/allocations.tsv),
488 in requested bytes and 1,050 in peak live bytes.

## Public controls

Two comparisons repeated 471 trials on each sample MILP, covering
466 distinct layouts. All four runs passed 11,304 audited and
10,833 supplied checks. Every status, objective, bound, residual
and LP count matched within each pair. The sole difference between
the scores is [the reference for `ic97_potential`](milp-sample.md#why-the-scores-differ).

| Revisions | Pivots on `neos-480878` | All sample instructions | All solve seconds |
| --- | ---: | ---: | ---: |
| `4c280591` → `bac0b33e` | 62,436 → 59,980 | −5.52% | 576.93 → 547.45 |
| `bac0b33e` → `d373b410` | 59,980 → 59,847 | −0.06% | 539.67 → 537.09 |

Only `neos-480878` changed pivot counts. In the first comparison
309 layouts used fewer and 155 used more. In the second, 54 used
fewer and 37 used more. Solve times rose on 5,763 and 5,377 sample
trials respectively. Timings come from separate paired runs.

On [five rounds of the larger panel](results/milp/recourse/final-check-compact.tsv),
each run kept 58/72 supplied and 62/72 audited. Ten models timed
out in every round. At one second 13 bounds improved, 13 weakened
and 24 held within `1e-8`. All 55 comparisons at fixed LP limits
matched in status, incumbent, bound, residual and pivots. On the
[combined price rewrites](results/milp/recourse/final-check-wide-mixed-prices.tsv),
both builds passed 53/72 audited. At timeout the incumbent was
better on `sp98ir` and worse on `neos-4954672-berkel`.

## Reproduction

The [run list](results/milp/recourse/runs.tsv) records the revisions
and all options. Use the [replay loop](milp-windings.md#reproduce-the-comparison)
with this list. The [binary hashes](results/milp/recourse/binaries.sha256)
and [pass counts](results/milp/recourse/passes.tsv) identify the
compared builds and each table's scores.

To repeat all independent solves omit `--only`. To generate a fresh
catalogue on standard output, use `--generate`.

```sh
mise exec -- uv run scripts/test_check_recourse.py
mise exec -- uv run scripts/check_recourse_sample.py \
  --only mixed-4127340 triple-2526098 overtake-329357171
```

With two release binaries, compare a reformulation under the same
one-second and one-relaxation limits.

```sh
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --baseline "$BASELINE" --panel recourse-sample --form mixed-prices \
  --orders 13507 --nodes 1 --only mixed-4127340 triple-2526098 \
  free-2525617 varied-75399176 > comparison.tsv
mise exec -- python3 scripts/report_milp_forms.py comparison.tsv \
  --panel recourse-sample --form mixed-prices --orders 13507 --nodes 1 \
  --only mixed-4127340 triple-2526098 free-2525617 varied-75399176
```
