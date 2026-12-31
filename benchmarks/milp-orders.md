# Competing production orders

In the [previous study](milp-lines.md#generated-models) one 29-date
schedule still had a 0.12% gap after one LP. The solver now certifies
the optimum of **1,727,002** in 2.25 ms with no LP. It also closes
all 49 other trials on that group of ten long schedules.

These are CPU results from December 31, 2026 on an M5 Pro. The
[run list](results/milp/orders/runs.tsv) compares `25327fad` with
`99393f81`. Both [release builds](results/milp/orders/binaries.sha256)
used `direct` on one thread. Neither used a GPU. Each of the 12,644
paired trials gave each solver one second, tolerance `1e-8` and any
tighter LP limit in the run list.
The first solver alternates within tables. Solver time excludes parsing
and export. Retired instructions cover the entire process.

## Where the proofs improved

The table shows selected development inputs at a limit of one LP.
The solver checks both the plan and the lower bound. On the first two
models the earlier plan was already optimal. On the last model the new
search also saves 50,000 in production cost.

| Model | Earlier plan | Earlier lower bound | New plan and bound | Pivots |
| --- | ---: | ---: | ---: | ---: |
| [29 dates, 11 products](results/milp/orders/generated-delayed-626189-base.tsv) | 1,727,002 | 1,724,929 | 1,727,002 | 22 → 0 |
| [Uneven charges](results/milp/orders/generated-price-1355204-base.tsv) | 84,480 | 81,920 | 84,480 | 52 → 0 |
| [Second price schedule](results/milp/orders/generated-price-1355749-base.tsv) | 986,013 | 919,363 | 936,013 | 31 → 0 |

The ten long inputs each ran in their original order, with two sets of
[shifted domains](results/milp/orders/generated-delayed-626189-mixed-shifted.tsv)
and two sets of [signed copies](results/milp/orders/generated-delayed-626189-mixed-copies.tsv).
Across 50 pairs, passes rose from 0 to 50. Pivots fell from 1,315 to
zero, instructions from 14.28 to 5.41 billion and total solve time
from 426 to 120 ms.

For the last two models in the table we also tried 12 more orders
of each combined rewrite. These [shifted](results/milp/orders/generated-permuted-1355204-shifts.tsv)
and [copied](results/milp/orders/generated-permuted-1355749-copies.tsv)
runs improved from 0 to 48 of 48, saving another 1,992 pivots.
These trials check sensitivity to representation. They reuse the
same underlying schedules.

## Which search runs first

Orders compete for machine time. Pricing a date turns the shared
capacity constraint into a charge on each order. The per-product
minimum costs, less the charges on all available time, give a lower
bound. Every proposed price vector goes through integral arithmetic
before it can change that bound.

- The [conflict search](../src/pdlp/milp/flow/shared/repair/conflicts.rs)
  selects the date with the largest charge on potential overload.
  If that overload is smaller than the capacity, it discounts the
  price in proportion. An overloaded schedule must shrink some order.
  A feasible schedule leaving priced time unused can also require a
  branch. To improve its cost, another plan must use enough of that
  time to offset the saving. Both branches keep the setup time of
  a newly opened order.
- [Price updates](../src/pdlp/milp/flow/shared/repair/support.rs)
  visit products in the same order as the primal moves. They use
  order data instead of column numbers. When a full stock search
  would be too large, successive price changes in the same direction
  accumulate. A change of sign resets the step. The number of
  pricing rounds stays fixed at the previous limit.
- [Backward recovery](../src/pdlp/milp/flow/shared/repair/trace.rs)
  starts at the last date. It charges the excess above the cheapest
  prefix ending at the same stock, plus unused priced capacity once
  per date. These nonnegative charges sum to the gap from the
  price bound. An early attempt starts at the smallest possible
  integer cost and doubles the range only after excluding every
  cheaper schedule.
- On compact stock ranges the final search can exclude all plans
  below the incumbent in one pass. At a date boundary two suffixes
  with identical stocks have the same possible prefixes. The
  cheaper suffix dominates. The table compares the full date and
  stock key, so a collision can only lose a pruning opportunity.
  The search skips quantity ranges that cannot improve the incumbent.

The conflict and stock searches share a budget of 2,359,296 stock
entries and quantity choices. A compact search reserves a third
for the final pass. It needs at most 256 lots and 32,768 prefix
entries. The product count times the sum of the joint stock counts
across dates must fit that reserved work. Truncated inventory tables
can still suggest a plan. They cannot exclude a cheaper one.
A [separate check for short horizons](../src/pdlp/milp/flow/shared/orders/path.rs)
tries to finish the proof before allocating a full layer of plans.

## Generated models

The two solvers ran 10,912 paired trials on 8,246 distinct generated
inputs. The harness gave each solve at most one LP. Of the 228 extra
passes, 138 came from schedules in [different physical units](../scripts/check_line_units.py)
and 90 from [new price and demand patterns](../scripts/check_line_profiles.py).
The other six families retained all their passes.

| Inputs | Models | Passes | Pivots | Solve time in ms |
| --- | ---: | ---: | ---: | ---: |
| Quantity and price units | 2,355 | 3,010 → 3,148 | 5,050 → 0 | 1,908 → 1,416 |
| Price and demand patterns | 1,715 | 1,985 → 2,075 | 8,699 → 0 | 995 → 394 |
| Setup prices | 1,679 | 1,830 | 13,745 | 300 → 272 |
| Line balances | 1,008 | 1,554 | 0 | 294 → 258 |
| Bottlenecks | 580 | 740 | 0 | 326 → 307 |
| Shared prices | 213 | 321 | 0 | 59.1 → 60.5 |
| Small shared lines | 236 | 364 | 0 | 30.3 → 30.5 |
| Early orders | 460 | 880 | 0 | 159.7 → 161.7 |
| **Total** | **8,246** | **10,684 → 10,912** | **27,494 → 13,745** | **4,073 → 2,901** |

LPs fell from 439 to 211. The remaining LPs were all in the setup
price family. No trial used more pivots. The largest checked residual
was below `2.33e-10`. Instructions fell from 346.13 to 312.27 billion.
They fell on 6,328 pairs and rose on 4,584. Individual times fell on
5,417 pairs and rose on 5,471, with 24 ties. Most of the time savings
came from a small fraction of the calls.

### Fresh inputs

After choosing the search rules we tested additional seeds on
2,849 models in 3,789 trials. These are included in the table above.
Both builds passed all 384 [new unit combinations](results/milp/orders/held-combinations.tsv)
and all 2,315 trials in seven other families, including
[combined rewrites](results/milp/orders/held-rewrite-setup-prices.tsv).

Two [additional](results/milp/orders/held-range-small.tsv)
[seed ranges](results/milp/orders/held-range-big.tsv) cover 850 price
and demand models. We also [shifted](results/milp/orders/held-range-shifts.tsv)
or [copied](results/milp/orders/held-range-copies.tsv) variables in 240
trials. Passes rose from 1,059 to 1,090 of 1,090. Nineteen gains were
on crowded lines and 12 on tiered prices. Pivots fell from 2,578
to zero and solve time from 459 to 212 ms.

The five new families vary the horizon from 14 to 23 dates on long
schedules, use 8 to 16 products on crowded lines, price just one
or two dates, use charges from zero to 100 or concentrate demand
in bursts. The [reference calculation](../scripts/check_line_prices.py)
first minimizes each product's cost with a common charge on every
unit of time. The generator sets capacity equal to usage on charged
dates. It can leave slack on free dates. Subtracting the cost of all
available capacity therefore yields both a lower bound and the cost
of a feasible plan. The solver receives the model without charges
or a proposed plan. [Ten separate HiGHS comparisons](../scripts/test_check_line_profiles.py)
check that the written models have those optima. These families
admit supporting prices by construction. Other schedules may have
a gap at every price.

## Sample and wider controls

On the [24-model sample](results/milp/orders/sample.tsv) we ran
49 trials per model. The [form generator](../scripts/mps_forms.py)
checks the transformed coefficients and bounds in exact arithmetic.
The harness checks returned points on both the transformed model
and the original. The [supplied objective](milp-sample.md#why-the-scores-differ)
for `ic97_potential` still accounts for the 49 rejected results.

| Sample | Before | After |
| --- | ---: | ---: |
| Supplied passes | 1,127 / 1,176 | 1,127 / 1,176 |
| Audited passes | 1,176 / 1,176 | 1,176 / 1,176 |
| Trials without an LP | 784 | 784 |
| LPs | 536,503 | 536,503 |
| Pivots | 9,488,151 | 9,488,151 |
| Total instructions in billions | 1,456.97 | 1,456.93 |
| Total solve time | 69.45 s | 69.46 s |
| Slowest solve | 491.30 ms | 489.64 ms |

The largest checked residual stayed below `2.49e-9`. The sample shows
no material change in overall speed. On `tr12-30`, 34 trials at
[one LP](results/milp/orders/public-ordered.tsv), nine at
[64 LPs](results/milp/orders/public-deeper.tsv) and nine at
[one second](results/milp/orders/public-timed.tsv) all closed at
130,596 before the first LP. Total time rose from 567 to 568 ms and
instructions from 10.19 to 10.22 billion. All 52 finished in under 12 ms.

On the wider panel the scores were the same for both builds.

| 72-model panel | Supplied | Audited | Timeouts | Numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [Original, per round in three rounds](results/milp/orders/compact.tsv) | 55 | 59 | 13 | 0 |
| [Signed copies](results/milp/orders/wider.tsv) | 55 | 59 | 13 | 0 |
| [Combined changes](results/milp/orders/compact-mixed.tsv) | 55 | 59 | 12 | 1 |
| [Combined with copies](results/milp/orders/wider-mixed.tsv) | 54 | 58 | 12 | 2 |

`glass4` returned a numerical error on both combined rewrites.
With copies, `sp98ir` also returned a numerical error and
`ran14x18-disj-8` timed out. At [64 LPs](results/milp/orders/fixed.tsv)
both builds passed 50 supplied and 54 audited checks, using 1,229 LPs.
The candidate used 19 extra pivots on `neos-1396125`, taking the panel
from 98,313 to 98,332. The objective and bound matched. The
[untimed probe](results/milp/orders/heap-original.tsv) used 23,885
pivots per build on that input in both repetitions.

## Allocation counts

We ran each of the 6,368 allocation pairs twice with identical output.
The [heap counter](milp-coordinates.md#allocation-counts) records
allocations within the solve. It includes the returned plan and
excludes parsing, stack storage and allocator overhead. Values below
use decimal MB. Peak is the largest live byte count in any one solve.

| Controls | Pairs | Requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Original panel at 64 LPs](results/milp/orders/heap-original.tsv) | 72 | 420,985 | 479.86 | 7.78 |
| [Combined changes](results/milp/orders/heap-mixed.tsv) | 24 | 24,034 | 54.50 | 11.64 |
| [With copies](results/milp/orders/heap-copies.tsv) | 24 | 27,101 | 64.55 | 18.01 |
| [`tr12-30`](results/milp/orders/heap-public-deeper.tsv) | 17 | 2,037 | 17.05 | 1.22 |
| [Generated schedules](results/milp/orders/allocations.tsv) | 6,231 | 592,884 → 586,754 | 462.05 → 419.41 | 1.33 → 0.75 |

Requests and bytes fell on 1,771 pairs and live peaks fell on 1,245.
None of the three measures increased. Some savings came from solving
fewer LPs. For prefix prices up to 1,024 entries, the solver uses an
8 KiB stack buffer. The stock table holds two labels in each of 1,021
buckets, just under 24 KiB of label data. Only the final pass initializes
these labels.

We repeated the six original-order trials where the
[previous study](milp-lines.md#allocation-counts) found a higher peak.
All six passed with identical LP and pivot counts across the two
current builds. Requests fell from 85 to 79 and bytes from 6,486,325
to 882,805. The [largest peak](results/milp/orders/heap-crowded-957531-base.tsv)
fell from 1,328,428 to 148,748 bytes. On each of the six models this
also brought the peak below the level before that study.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/orders/runs.tsv` and the two
revisions above. Use this study's scripts for both solver builds.
The [passes](results/milp/orders/passes.tsv) and
[allocation changes](results/milp/orders/allocations.tsv) record
expected counts for every table. The tests recount the raw results,
match all tables to the run list and check the totals for the study.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_shared_lots test_check_line_balance test_check_bottlenecks \
  test_check_early_orders test_check_line_units test_check_line_prices \
  test_check_setup_prices test_check_line_profiles
mise run bench-test
```
