# Choosing production levels across periods

A factory can leave a machine idle or choose one of several rates.
Today's output limits tomorrow's. Some choices also compete for
equipment across periods. Two models with these constraints,
`gmu-35-40` and `gmu-35-50`, had timed out at one second. A single
root relaxation now suffices on both. On the [72-model panel](#public-models)
this raised the audited count from **63 to 65** and the supplied
count from **59 to 61** in each of three paired rounds.

## What makes a choice affordable

The [reader](../src/pdlp/milp/ramp/model.rs) follows the equations
that define output and the inequalities linking consecutive totals.
It uses coefficients and bounds. Names and the order of the rows,
periods and alternatives carry no information. It can recover
reversed and shifted variables, unit changes and split constraints.
Unsupported structures continue through ordinary MILP search.

* When amounts and costs have small exact units, the
  [dynamic program](../src/pdlp/milp/ramp/profile.rs) measures each
  period in its own units. It keeps the cheapest way to produce a
  total for each pattern of occupied equipment. With the same
  pattern, a cheaper prefix producing at least as much permits all
  the same continuations. A sweep in descending output order removes
  dominated prefixes. An equipment bit stays live through gaps in
  use. Another resource can reuse it after the last conflict. This
  path can finish before the first LP.
* Otherwise the [price calculation](../src/pdlp/milp/ramp/price.rs)
  uses multipliers from the first optimal relaxation. It computes
  a conservative lower bound in the input coordinates. Deviating
  from the cheapest bound of a variable spends part of the gap
  between that lower bound and the current cutoff. Leaving a priced
  machine idle also spends part of the gap. A shared alternative
  can satisfy several rows, so the code splits its charge among them.
* Suppose the next output obeys `a q ≤ b p + r`, with `a > 0`
  and previous output `p`. If the unused capacity costs `y > 0`
  per unit and the remaining gap is `G`, a competitive plan needs
  `b p + r − G/y ≤ a q ≤ b p + r`. The
  [subset search](../src/pdlp/milp/ramp/join.rs) splits independent
  groups in two, indexes possible sums on one side and looks up
  only the intervals that can match the other side. The gap
  narrows as the search pays for its choices.

The [search](../src/pdlp/milp/ramp.rs) widens the initial cutoff
if there is no plan below it. An interrupted traversal cannot
establish optimality. Bounds round outwards. Comparisons at ambiguous
row endpoints use exact product sums, and the final point must pass
the original model checks. A directly priced output must also be
exactly representable. If a necessary check fails, the general
solver takes over. These are solver checks. This study adds no Lean
proof of the production search.

## Public models

The [production comparison](results/milp/production/runs.tsv)
pairs `aa26f004` with `fcd032ca`. Tables beginning with `early-`
or `heap-early-` use `63c6d9ec`, the first version supporting both
price search and output profiles, as their baseline. LP counts
include retries. An iteration counts a simplex pivot or a bound flip.

| Selection | Pairs | Audited passes before → after | LP solves before → after | Iterations before → after | Instructions | Total solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Sample](results/milp/production/passes.tsv) | 720 | 720 → 720 | 251,744 → 251,744 | 5,143,997 → 5,143,997 | +0.002% | 28.747 → 28.790 |
| [Original compact panel](results/milp/production/compact.tsv) | 216 | 189 → 195 | 1,220,000 → 1,146,664 | 7,161,364 → 6,772,436 | −19.19% | 34.968 → 29.079 |
| [Compact at 64 LPs](results/milp/production/short.tsv) | 216 | 174 → 180 | 2,970 → 2,592 | 190,663 → 140,275 | −3.42% | 6.081 → 5.915 |
| [Two production models](results/milp/production/totals-deadline.tsv) | 18 | 0 → 18 | 190,482 → 18 | 1,223,546 → 44,631 | −98.72% | 18.006 → 0.295 |
| [Same two at 1,024 LPs](results/milp/production/totals-fixed.tsv) | 6 | 0 → 6 | 6,144 → 6 | 102,718 → 14,877 | −91.78% | 0.933 → 0.099 |

Each sample pass covered 17 optima and seven infeasibility decisions.
The [integer proof](milp-sample.md#why-the-scores-differ) gives
3,942 for `ic97_potential`. The frozen reference lies outside the
scoring tolerance. The sample passed **23/24 supplied and 24/24
audited** in all 30 passes, with 23 distinct combinations of form
and order per model. The two builds agreed on status, objective,
bound, residual and iterations. The new build took longer in 442
pairs. Its slowest solve took 352 ms rounded up.

In the original compact panel, total solve time fell 16.84% and
cycles fell 16.51%. The new build took longer in 110 pairs.
Seven models still timed out each round. They were `gen-ip002`,
`gen-ip021`, `gen-ip054`, `mas74`, `mas76`, `pk1` and `sp98ir`.
Of the 21 interrupted pairs, seven bounds improved, five worsened
and nine tied within `1e-8`. The time limit can change how far
search gets. At 64 LPs only the two production models changed
their iteration counts. [Three runs of `neos17`](results/milp/production/closed.tsv)
still finished within 4,096 LPs.

The two production models ran in original, reversed and shuffled
order for three rounds. Median solve times were 9.70 and 23.44 ms.
All 18 finished within 28 ms. Their maximum violation was below
`1.57e-13`.

## Changes in formulation

With a one-LP cap the previous solver stopped on all 184 trials.
The production code closed 183, using 27.94% fewer iterations.
Finishing the search cost 11.61% more instructions and 81.69% more
time than stopping early. It took longer in 176 pairs. The
[remaining case](results/milp/production/totals-mixed.tsv) was a
reordered `gmu-35-50` with several simultaneous changes.

A separate comparison against `63c6d9ec` repeated 21 forms in eight
new orders on each model. The earlier solver finished 335/336 in
one LP. The new one finished 336/336. Iterations fell from
1,410,339 to 1,031,658, instructions fell 47.79% and time fell
from 10.261 to 6.634 seconds. Twenty trials took longer.

## Independent production problems

The [generator](../scripts/check_ramp_choices.py) makes 3–6 periods,
5–9 groups per period and different rates and payoffs in each group.
The [reference calculation](../scripts/test_check_ramp_choices.py)
checks small problems by exhaustive enumeration and compares larger
examples with HiGHS. For the measured runs a separate Python
dynamic program computes the optimum in batches. It enumerates
possible owners of permits used in different periods.

| Family | Distinct models | Trials | Optima within one LP before → after |
| --- | ---: | ---: | ---: |
| Growing, declining or varying capacity, shared equipment and idle options | 312 | 504 | 0 → 504 |
| A different output unit each period | 312 | 504 | 0 → 504 |
| Returning, overlapping and seasonal permits | 208 | 336 | 0 → 336 |

Across the 1,344 trials the solver matched every reference without
an LP. The maximum violation was below `1.87e-9`. The baseline
stopped at the LP cap after 153,874 iterations in total. Instructions
fell 64.83%, cycles fell 52.09% and solve time fell from 2.486 to
0.186 seconds. These generated problems share a model family with
the implementation. They test variation within that family.

## Allocation measurements

The [heap records](results/milp/production/allocations.tsv) count
Rust allocation requests, total requested bytes and peak live
requested bytes during a solve including the returned solution.
They exclude input parsing and do not measure process RSS. All
1,837 pairs repeated byte for byte with the same LP caps and no
clock limit. The groups below overlap in model selection.

| Selection | Pairs | Requests before → after | Requested bytes before → after | Largest peak in bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| Public controls including 38 replays at observed LP limits | 401 | 9,656,589 → 9,593,451 | 3,037,602,251 → 2,831,289,998 | 17,266,040 → 17,266,040 |
| [Two models at 1,024 LPs](results/milp/production/heap-totals-fixed.tsv) | 6 | 174,878 → 8,528 | 560,159,543 → 15,671,600 | 2,388,150 → 1,629,956 |
| Changed formulations against the earlier implementation | 64 | 92,530 → 106,892 | 231,150,238 → 210,128,894 | 2,863,905 → 2,467,404 |
| Generated problems | 1,344 | 418,905 → 83,700 | 341,108,317 → 91,860,900 | 521,272 → 320,419 |

In the public controls 395 pairs were identical. One peak rose
from 1,242,778 to 1,629,956 bytes on `gmu-35-40`. The new production
search needs its own tables. Against the 22 one-LP runs that
previously stopped early, all 22 requested more bytes and had higher
peaks. In the 64 pairs against the earlier implementation, 55 needed
more allocation requests, nine needed more bytes and 11 had higher
peaks. Among the generated trials, 93 requested more bytes and 427
had higher peaks. All used fewer requests.

## A rejected pivot

In [one mixed order](results/milp/reprice/previous-mixed.tsv)
the simplex forward and transpose solves disagreed on a tiny
pivot after 3,916 iterations. A second LP with a cold basis found
the optimum. The [updated simplex](../src/pdlp/simplex.rs)
rebuilds the factors of the current basis when updates are
present and chooses a fresh pivot. It keeps completed bound flips
and all work already charged. A fresh factor with the same problem
still triggers the existing numerical stop. A separate three-row
test reproduced the failure and now closes in three iterations.

The [recovery comparison](results/milp/reprice/runs.tsv) pairs
`fcd032ca` and `f6d3dc12`. All **184 previous and 336 fresh
trials** closed in one LP. Only the previously interrupted trial
changed its iteration count. Across the 184 the extra work to
finish it raised instructions by 0.50% and time by 0.55%.
Across the 336 fresh runs instructions rose 0.03% and time rose
0.07%. Every fresh run agreed on objective, bound and residual.

[Allowing two LPs](results/milp/reprice/previous-retry.tsv) gives
a comparison at the same optimum. The repair took 4,495 iterations
instead of 8,398 and 60.25% fewer instructions in that pair.
[Requests](results/milp/reprice/heap-previous-retry.tsv) fell from
3,955 to 2,027 and requested bytes from 5,794,317 to 3,723,056.
At one LP, completing the same run needed 221 more requests
and 395,604 more bytes. All 431 other [heap pairs](results/milp/reprice/allocations.tsv)
were identical. These include the 39 distinct LP limits from both
builds on the seven remaining timeouts.

A different shuffle gave the same [sample scores](results/milp/reprice/passes.tsv)
in 30 passes. The two builds used 252,208 LPs and 5,244,367
iterations each. Solve times were 28.644 and 28.643 seconds.
The original [compact panel](results/milp/reprice/compact.tsv)
again passed 61/72 supplied and 65/72 audited in each of three
rounds. The 21 unfinished searches had the same feasible costs,
eight stronger bounds, four weaker bounds and nine ties within
`1e-8`. All differences disappeared at the matched LP limits.

### Shared solver checks

All four Netlib rounds passed 91/91 with both methods. In each
Maros–Mészáros round all 138 QP solutions passed the independent
residual checks. The same six objectives differed from the
published values at `1e-6`. The LP and QP answers were unchanged,
including iteration counts for LPs. The [Netlib allocation counts](results/milp/reprice/controls/heap-after.tsv)
matched the baseline exactly. Explicit simplex took longer in
each of four rounds.

| Method | Rounds | Solve seconds before → after | CPU instructions |
| --- | ---: | ---: | ---: |
| [Simplex](results/milp/reprice/controls/final-simplex.tsv) | 4 | 38.996 → 39.262 | −0.01% |
| [Automatic LP](results/milp/reprice/controls/final-auto.tsv) | 4 | 10.310 → 10.348 | −0.02% |
| [QP](results/milp/reprice/controls/maros.tsv) | 2 | 3.008 → 3.011 | Unmeasured |

## Grouping sparse prices

On a row with scattered column indices, the solver can load four
indices and coefficients together before updating their prices. It
keeps the additions in the original order, including across rows.
A trailing group of one to three still uses the scalar loop.
The regression test mixes cancellation, consecutive columns and
uneven tails. No additional buffer is needed.

The new build was `7cabb92c`. Both [direct comparisons](results/milp/pricing/controls/binaries.sha256)
and [comparisons isolating the pricing change](results/milp/pricing/controls/initial.sha256)
kept all 91 LP and 138 QP answers and the same residuals. The
six QP reference differences persist. All Netlib [allocation records](results/milp/pricing/controls/heap-after.tsv)
were unchanged.

| Baseline | Method | Rounds | Solve seconds before → after | CPU instructions |
| --- | --- | ---: | ---: | ---: |
| Before pivot recovery | [Simplex](results/milp/pricing/controls/final-simplex.tsv) | 4 | 38.288 → 37.961 | −0.50% |
| Before pivot recovery | [Automatic LP](results/milp/pricing/controls/final-auto.tsv) | 4 | 10.179 → 10.140 | −0.08% |
| Before pivot recovery | [QP](results/milp/pricing/controls/maros.tsv) | 2 | 2.968 → 2.970 | Unmeasured |
| With pivot recovery | [Simplex](results/milp/pricing/controls/initial-simplex.tsv) | 4 | 39.195 → 38.539 | −0.49% |
| With pivot recovery | [Automatic LP](results/milp/pricing/controls/initial-auto.tsv) | 4 | 10.333 → 10.301 | −0.06% |
| With pivot recovery | [QP](results/milp/pricing/controls/trim-maros.tsv) | 2 | 2.996 → 2.995 | Unmeasured |

Explicit simplex took less time in all eight rounds. Relative to the
build before recovery, the total fell 0.85%, with 154 of 364 pairs
slower. Relative to recovery alone, the total fell 1.67%, with 88
slower pairs. Automatic LP time fell 0.39% and 0.31% respectively.
Three of four automatic rounds improved in each comparison.

The [MILP comparisons](results/milp/pricing/runs.tsv) used the build
with pivot recovery as the baseline. All 184 previous layouts, a
retry with two LPs allowed and another 336 fresh trials took one LP
each. Across the 336 fresh trials CPU instructions fell 0.24% and
time fell 0.57%. The [30 sample passes](results/milp/pricing/passes.tsv)
kept every status, cost, bound, residual, LP count and pivot count.
Each build used 251,825 LPs and 5,161,640 pivots. Solve time moved
from 29.011 to 28.980 seconds and instructions changed by less
than 0.001%. The largest residual was below `1.17e-10`. The slowest
new solve took 351 ms or less.

The [original compact panel](results/milp/pricing/compact.tsv)
again passed 61/72 supplied and 65/72 audited in each of three
rounds. The same seven searches hit one second each round.
Compared with recovery alone, the feasible costs matched, seven bounds
improved, four weakened and ten tied within `1e-8`. Solve time fell
from 29.105 to 29.013 seconds over all 216 pairs. Time rose in 101.
At all 38 distinct LP limits from these 21 pairs the builds agreed
on the answers and amount of work. All 432 [allocation pairs](results/milp/pricing/allocations.tsv),
including the 38 replays, matched across builds and repeated exactly.

## Reproduce

The January 2 comparisons used release builds with `direct` on one
Apple M5 Pro CPU thread, binary64 and no GPU. MILPs had one second
and `1e-8` tolerance. Some runs also had an LP limit. LP and QP
controls had ten seconds and `1e-8` and `1e-6` respectively.
Build order alternated. Process instructions and cycles include
startup and I/O. Solve times exclude parsing and printing.
The 24 and 72 models include development cases. Timing and coverage
on this machine do not guarantee results on other problems.

Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
using the [production](results/milp/production/runs.tsv),
[recovery](results/milp/reprice/runs.tsv) and
[pricing](results/milp/pricing/runs.tsv) run lists. Each row gives
the tool, builds and exact arguments. Check the hashes for the
[production](results/milp/production/binaries.sha256),
[recovery](results/milp/reprice/binaries.sha256),
[pricing](results/milp/pricing/binaries.sha256) and
[continuous](results/milp/reprice/controls/binaries.sha256) builds.
Use the [LP and QP commands](milp-throughput.md#reproduce-the-follow-up)
for the continuous panels. For a minimal replay of the failed
layout and the independent generator checks, run

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel compact --only gmu-35-50 --form mixed --orders 3115630 --nodes 1
mise exec -- uv run --no-project scripts/test_check_ramp_choices.py
mise run bench-test
```
