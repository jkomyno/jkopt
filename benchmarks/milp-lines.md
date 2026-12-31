# Shared production lines

The solver reached 130,596 on `tr12-30` in each of 116 trials.
Every solve finished in under 13 ms without starting an LP. That
raises passes on the wider panel to 55/72 using the supplied
references and 59/72 using the audited ones. All 24 models in the
smaller sample still passed the audit in 49 trials each.

The [run list](results/milp/lines/runs.tsv) compares `025dcff3`
with `25327fad` on December 31, 2026. Both [release builds](results/milp/lines/binaries.sha256)
use `direct` and one M5 Pro CPU thread. No GPU ran. For each of
9,702 CLI pairs, both builds got one second per solve with tolerance
`1e-8` and any tighter LP limit in the run list. Run order alternates
within tables. Times exclude parsing and export. Instruction counts
cover the entire process. The harness verifies each reformulation
in exact arithmetic. It checks solutions on the rewritten model
and again after restoring the original coordinates.

## Public model

On `tr12-30` the earlier solver found a plan at 130,967. Even after
[64 LPs](results/milp/lines/public-deeper.tsv) its lower bound was
130,153. The new solver found a plan costing 130,596 and a matching
lower bound. The largest residual across the 116 trials was below
`3.64e-12`.

The first row includes [eight orderings](results/milp/lines/public-ordered.tsv)
and six orders each of 15 more formulations. Changes include row signs
and scales, split equalities, redundant rows, explicit slacks, a separate
cost variable, shifted integer domains and [signed variable copies](results/milp/lines/public-mixed-copies.tsv).
The two longer runs use three orders and three rounds each.

| Limit | Passes | LPs before | Iterations before | Total solve time in ms |
| --- | ---: | ---: | ---: | ---: |
| [1 LP](results/milp/lines/public-mixed-shifted.tsv) | 0 → 98 | 98 | 73,435 | 639 → 1,080 |
| [64 LPs](results/milp/lines/public-deeper.tsv) | 0 → 9 | 576 | 45,807 | 741 → 97 |
| [1 second](results/milp/lines/public-timed.tsv) | 0 → 9 | 20,369 | 271,440 | 9,001 → 97 |

Solving to completion costs more than stopping after one relaxation
on many layouts. Instructions increased in 74 of the 98 one-LP
pairs and solve time in 81. At 64 LPs and one second both measures
fell on every pair. In the one-second comparison instructions fell
from 161.93 to 1.72 billion. All nine earlier runs timed out.

## Generated models

The independent checks cover 5,772 inputs in 7,906 trials.
With at most one LP per run, passes rose from 4,778 to 7,905.
The candidate used no LP on 7,630 trials. The other 276 used
a single continuous master. The largest residual was below
`2.33e-10`. All earlier passes held.

| Family | Distinct models | Passes | Iterations | Total solve time in ms |
| --- | ---: | ---: | ---: | ---: |
| [Line balance](results/milp/lines/generated-fresh-cm.tsv) | 1,566 | 1,952 → 2,052 | 6,556 → 0 | 339 → 343 |
| [Two bottlenecks](results/milp/lines/generated-fresh-pm.tsv) | 1,324 | 1,451 → 1,648 | 108,781 → 0 | 902 → 644 |
| [Inventory prices](results/milp/lines/generated-line-price.tsv) | 48 | 96 → 96 | 0 → 0 | 27 → 28 |
| [Joint inventory](results/milp/lines/generated-line-shared.tsv) | 48 | 96 → 96 | 0 → 0 | 15 → 15 |
| [Early orders](results/milp/lines/held-early.tsv) | 285 | 0 → 605 | 217,436 → 0 | 2,083 → 108 |
| [Quantity units](results/milp/lines/held-scaled.tsv) | 696 | 342 → 1,183 | 358,883 → 22 | 3,638 → 347 |
| [Setup prices](results/milp/lines/held-prices.tsv) | 1,805 | 841 → 2,225 | 689,712 → 16,922 | 6,941 → 309 |

Across all seven families, iterations fell from 1,381,368 to
16,944, instructions from 509.78 to 219.98 billion and solve time
from 13.95 to 1.79 seconds. The line balance and inventory price
families took slightly longer overall. Instructions increased on
2,475 pairs and solve times on 2,848. Four fractional-price trials
took more iterations. Three of these gained a pass. On
[one already solved case](results/milp/lines/generated-prices-independent.tsv)
the master took 42 iterations after the earlier build used no LP.
All four ran faster.

The `held-` tables cover 1,381 models from additional seeds chosen
after the solver changes. These include combined [row, domain and
variable changes](results/milp/lines/held-amounts-mixed-copies.tsv).
Passes here rose from 1,455 to 2,808 of 2,809. The one miss was
[`line_units-long-626189`](results/milp/lines/held-scaled.tsv).
There are 11 products across 29 dates. The new build found the
independently computed optimum of 1,727,002. Its lower bound
of 1,724,929 left a 0.12% gap at the one-LP limit.

Each reference uses the generated coefficients. It receives neither
the jkopt plan nor the solver bound.

- [Stock enumeration](../scripts/check_shared_lots.py) and
  [line balance](../scripts/check_line_balance.py) price small joint
  inventories. The second keeps the capacity used so far as an extra
  axis while inserting one product at a time.
- [Two bottlenecks](../scripts/check_bottlenecks.py) enumerates a
  product's cost conditioned on two line loads and combines products
  under both capacities. Every other date has enough capacity even if
  all orders reach their limits.
- [Large early orders](../scripts/check_early_orders.py) compares the
  cost of carrying stock with the savings from closing a setup. It
  checks the price assumptions needed to cover consecutive deficits.
- [Changing units](../scripts/check_line_units.py) changes the scale
  of flows and perturbs fixed charges independently. The reference
  enumerates the original smaller integral network at the new charges.
- [Inventory prices](../scripts/check_line_prices.py) uses a separate
  stock enumeration per product. [Setup prices](../scripts/check_setup_prices.py)
  enumerates every subset of setup dates and assigns each demand to
  the cheapest available source. Both require a joint plan that fits
  the line and fills every date with a positive price. The fractional
  family clears denominators before comparing costs. The prices and
  plans stay out of the solver input.

Known supporting prices guarantee a tight price bound for those
families. The other generators exercise schedules without this
assumption. Rewriting the same instance tests sensitivity to the
formulation. It does not create an independent optimum.

## Production limits and bounds

The solver walks stock columns to recover each product's dates.
Every path must use the same sequence of capacity rows. On each date
a product consumes its quantity plus a setup time if it opens an order.
The recognizer checks the row signs, costs and limits in the
[input model](../src/pdlp/milp/flow/shared.rs).

With the switches fixed, production and stocks form a network flow
with integral demands and capacities. Some optimum is integral even
if the input makes these columns continuous. This also justifies
[dividing quantities](../src/pdlp/milp/flow/shared/units.rs) by their
common divisor after tightening. Fixed charges keep their value.
Unit charges change with the quantity unit. A candidate has to pass
the original rows and objective after restoring the units.

### Deciding when to produce

For each product, the cost of advancing one unit from date `t` to
`t − 1` is the earlier unit price plus holding cost minus the later
unit price. The [setup search](../src/pdlp/milp/flow/shared/orders.rs)
requires these differences to be nonnegative. It provisionally
assigns each demand to the last open date on or before its due date.

Suppose that assignment overloads a date by `D`. At least `D` units
of its own demand block have to move to earlier open dates. The
blocks are disjoint, so the solver can add their minimum advancement
costs. When the preceding date is closed, it can also charge for a
second period. A [reverse search](../src/pdlp/milp/flow/shared/orders/path.rs)
keeps each product's next setup and the pending overload. Across
equal next dates, a cheaper state with no more overload dominates.

A small search stores predecessors and proposes a plan. The solver
moves quantities into spare earlier slots and checks the resulting
stocks and line loads. A wider search can certify the cost without
retaining predecessors. Even a discarded state could win, so the
lower bound includes the cheapest discard across all layers. Conversely,
if one complete relaxed path already costs less than the feasible plan,
widening this relaxation cannot certify that plan.

### Pricing the shared capacity

At nonnegative line prices, charge each order for its load and subtract
the price of the full capacity. Dropping individual limits leaves a
shortest path per product. With fixed setups each demand can use its
cheapest earlier source. Once two sources are available, their relative
cost stays constant on later dates. Breaking ties consistently therefore
gives consecutive demand blocks even when unit prices fall sharply.

[Price sweeps](../src/pdlp/milp/flow/shared/price.rs) choose an interior
price when an interval fills the line exactly. This avoids making several
products switch at the same endpoint. For an order from `t` to `u`,
its extra cost over the best prefix is `left[t] + order_cost − left[u]`.
These nonnegative differences telescope. To reach the rounded lower
bound, their sum and the toll on unused capacity must fit in the
rounding allowance. The solver tries shortest paths first, then spends
that allowance while reserving room. Only an independently checked
plan attaining the bound can finish this step.

The [continuous master](../src/pdlp/milp/flow/shared/price/columns.rs)
allows a convex combination of schedules per product. Item-based
Dantzig–Wolfe decompositions have a [published history in capacitated
lot sizing](https://www.tandfonline.com/doi/full/10.1080/10556780902992837).
Here only the basis is stored. Along one dual simplex direction, each
schedule's reduced cost is affine. Once all schedules of a product
are feasible at a trial step, shorter steps along the same direction
can skip that product. Each pivot starts a new check.

Floating-point simplex proposes prices and a point. The bound is
recomputed with integer shortest paths on a price grid of `2⁻²³`,
summing products in `i128`. The point must satisfy every original
limit. One master counts as one LP. The iteration counter includes
the initial and final pricing passes, the ratio searches and the
attempted pivots. Direct path searches still cost CPU time even
when both counters are zero.

### Stock limits and competing orders

For small stock ranges, a [rolling table](../src/pdlp/milp/flow/shared/repair.rs)
prices one product against residual capacity. Adjacent rows share a
buffer, and predecessors take space only for represented stocks.
If `m` movable orders overload a date by `E`, at least one must give
up `ceil(E / m)` units of line time, including setup time when it
closes. [Branching on the first such order](../src/pdlp/milp/flow/shared/repair/conflicts.rs)
requires repricing just that product. A clipped table can only propose
a plan, so the solver defers that allocation until after pricing.

A [pooled relaxation](../src/pdlp/milp/flow/shared/aggregate.rs)
also handles runs of consecutive capacity deficits. It reserves
stock required by individual production limits, then prices additional
stock at the cheapest available marginal costs across products.
It accepts a solution only if a feasible plan meets the lower bound.

## Sample and wider controls

In all 1,176 [sample runs](results/milp/lines/sample.tsv),
both builds used the same number of LPs and iterations for each
input. Both passed 1,127 supplied and 1,176 audited checks.
[One reference](milp-sample.md#why-the-scores-differ) accounts for all 49 discrepancies.
The new build stayed under 458 ms in every case, including the
[combined changes with copies](results/milp/lines/broad-mixed-copies.tsv).
Totals across the sample were 70.59 → 70.55 seconds and
1,463.46 → 1,463.49 billion instructions.

The following results are per 72 models. None of the earlier
passes were lost. The new pass in each row is `tr12-30`.

| Panel | Supplied | Audited | Timeouts | Numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [64 LPs](results/milp/lines/fixed.tsv) | 49 → 50 | 53 → 54 | 0 | 0 |
| [Original, each of three rounds](results/milp/lines/compact.tsv) | 54 → 55 | 58 → 59 | 14 → 13 | 0 |
| [Signed copies](results/milp/lines/wider.tsv) | 54 → 55 | 58 → 59 | 14 → 13 | 0 |
| [Combined changes](results/milp/lines/compact-mixed.tsv) | 54 → 55 | 58 → 59 | 13 → 12 | 1 |
| [Combined changes with copies](results/milp/lines/wider-mixed.tsv) | 53 → 54 | 57 → 58 | 13 → 12 | 2 |

At 64 LPs, 18 models still reached the limit. The 13 timeouts
on the original models were `berlin_5_8_0`, `neos-1396125`,
`gen-ip002`, `gen-ip021`, `gen-ip054`, `glass4`, `gmu-35-40`,
`gmu-35-50`, `mas74`, `mas76`, `neos17`, `pk1` and `sp98ir`.
Under combined changes `glass4` reported a numerical error.
Adding copies also caused a numerical error on `sp98ir` and
a timeout on `ran14x18-disj-8`. These failures occurred on both
builds.

## Allocation counts

Each of 5,931 pairs was measured twice. The repeats agreed byte
for byte. The [heap probe](milp-coordinates.md#allocation-counts)
measures allocations inside the solve, excluding model parsing.
Requested bytes are cumulative. Peak live bytes count simultaneous
requests. The units below are decimal.

| Panel | Pairs | Allocation requests | Requested MB | Largest live peak in MB |
| --- | ---: | ---: | ---: | ---: |
| [Original, 64 LPs](results/milp/lines/heap-original.tsv) | 72 | 499,541 → 420,985 | 518.70 → 479.86 | 7.78 → 7.78 |
| [Combined changes](results/milp/lines/heap-mixed.tsv) | 24 | 24,034 → 24,034 | 54.50 → 54.50 | 11.64 → 11.64 |
| [With copies](results/milp/lines/heap-copies.tsv) | 24 | 27,101 → 27,101 | 64.55 → 64.55 | 18.01 → 18.01 |
| [`tr12-30` in multiple layouts](results/milp/lines/heap-public-deeper.tsv) | 17 | 277,315 → 2,286 | 150.24 → 19.78 | 2.91 → 1.22 |
| [Generated schedules](results/milp/lines/heap-held-scaled.tsv) | 5,794 | 3,003,048 → 324,439 | 5,507.46 → 265.54 | 5.20 → 1.33 |

The `tr12-30` rows overlap by one original solve at 64 LPs. That solve
alone explains the change on the original panel. It used 15 requests
for 837,588 bytes, down from 78,571 requests for 39,674,392 bytes.
Its live peak fell from 2,880,362 to 766,392 bytes.

Across all pairs, requests fell on 5,812 and never increased.
Total bytes fell on 5,807 pairs and rose on five. Live peaks fell
on 5,715 pairs and rose on six. All increases were in the crowded
setup family and all six gained a pass. The [largest increase](results/milp/lines/heap-prices-added.tsv)
was 931,338 requested bytes and 1,113,404 live bytes. These counts
include different amounts of search work.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/lines/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision. Use the scripts
from this study for both builds.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_shared_lots test_check_line_balance test_check_bottlenecks \
  test_check_early_orders test_check_line_units test_check_line_prices \
  test_check_setup_prices
mise run bench-test
```
