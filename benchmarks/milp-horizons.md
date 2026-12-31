# Sharing a production line across dates

With a limit of one LP per solve, jkopt matched **10,702 of
10,702 known optima** on the [new schedules](results/milp/horizons/passes.tsv),
up from 6,807. It also eliminated the last 32 LPs and 1,274
pivots on [17,832 earlier trials](milp-balances.md#one-lp-per-solve).
The solver still does work when the count is zero. It prices
production plans, searches tied orders and checks the resulting
quantities against the input.

## One LP per solve

| Schedules | Pairs | Passes before → after | Earlier LPs | Earlier pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Initial schedules | 5,670 | 3,796 → 5,670 | 2,046 | 2,539,138 | 1,184.79 → 301.75 | 45.324 → 5.288 |
| First rewrites | 272 | 152 → 272 | 128 | 167,786 | 115.96 → 22.22 | 4.925 → 0.469 |
| All 18 forms | 4,080 | 2,456 → 4,080 | 1,704 | 2,242,043 | 1,104.73 → 296.80 | 46.747 → 6.470 |
| Holdout | 680 | 403 → 680 | 309 | 272,166 | 177.24 → 57.60 | 7.678 → 1.351 |
| New schedules | 10,702 | 6,807 → 10,702 | 4,187 | 5,221,133 | 2,582.71 → 678.36 | 104.674 → 13.578 |
| Earlier controls | 17,832 | 17,832 → 17,832 | 32 | 1,274 | 514.23 → 515.00 | 7.404 → 7.477 |

The new schedules took 87.0% less solve time in total. The
earlier solver reached its LP limit on all 3,895 misses. The
largest checked violation fell from `7.09e-9` to `4.66e-10`.
There were 2,658 pairs with more process instructions and
3,068 with more solve time. The earlier controls took 1.0% more
time in total. All 17,279 optima and 553 infeasibility results
held. The 32 LPs removed were all on models with setup prices.

There are **6,112 underlying new models**. Each of the first
5,670 ran once. Next came 68 models in four layouts and 204
in twenty layouts. A failure on one of the twenty layouts
informed the final change. In particular, a zero demand can
make production, stock and a copy interchangeable in a balance.
In a tie the [copy reducer](../src/pdlp/milp/reduce/aliases/anchors.rs)
now prefers keeping the inequality terms together. A production
capacity constraint then stays attached to production.

After freezing the solver at `6d16c04b`, we drew fresh seeds for
170 further models. Each ran with copies and with a combination
of copies, price transfers and other changes, each in two orders.
The [run list](results/milp/horizons/runs.tsv) records those
seeds under `post-`. The holdout tests fresh data in the same
families. The generator constructs problems with matching price
bounds, so these results cannot predict coverage on arbitrary
scheduling problems.

## Checking the optimum independently

The [generator](../scripts/check_horizons.py) varies demand,
holding costs, setup charges, production and storage limits, and
the capacity used to start a batch. Some cases have zero holding
cost or multiple cheapest orders. The longest horizon has 64
dates and the largest line has 32 products. The MPS files contain
only model data. The solver receives neither the reference
prices nor the schedule.

For a nonnegative vector of prices `p`, add `p[t]` to the cost
of one unit of capacity on date `t`. Remove the capacity and
private limits. For each product track the cheapest history for
every possible most recent supplier. A new supplier starts from
the cheapest history and pays a setup charge. Continuing an
earlier supplier pays the delivered cost of the new demand.
Holding costs after a date affect every earlier supplier equally,
so a displaced supplier never needs to take over again.

The sum of these relaxed costs less `p·capacity` is a lower
bound. The reference checks an actual plan against each private
limit and all shared capacities, including setup time. Its
adjusted cost for each product must equal that product's minimum
and each date with positive price must be full. These equalities
certify the original cost. The checks use integer or rational
arithmetic. [Tests](../scripts/test_check_horizons.py) also compare
the forward scan with exhaustive choices of setups on 216 small
paths and check 16 small models with HiGHS.

## How the solver finds a plan

Changing the price of one date can displace an order to another
full date. Moving the two prices together can improve a bound
even when neither price alone helps. The
[joint search](../src/pdlp/milp/flow/shared/price/columns/dilation.rs)
uses excess capacity demand as a supergradient. It adjusts the
step using the change `d` in projected excess demand, following
the space dilation in [Shor's R-algorithm](https://cs.nyu.edu/~overton/papers/pdffiles/shor.pdf).
For a positive denominator the update is

```text
v = P d
P ← P − 3 v vᵀ / (4 dᵀv)
```

The solver stores only one triangle of `P` and the last product
of `P` with the direction. Each new step needs one matrix-vector
product. A price on a date with no capacity can rise to the
ceiling without weakening the bound. The floating-point update
only proposes prices. The solver rounds them to nonnegative
multiples of 1/4,096 and recomputes the bound in integers.
The step lengths and the limits of 96 or 160 proposals are
heuristics.

For each product the [backward scan](../src/pdlp/milp/flow/shared/price/columns.rs)
prices the cheapest remaining orders. For more than 24 dates it
uses a lower envelope of delivery costs. The
[quantity reduction](../src/pdlp/milp/flow/shared/units.rs)
factors a common unit out of demands, capacities, setup times and
limits. With the setup decisions fixed, this leaves a flow problem
with integral supplies and capacities, so some optimum has
integral quantities in those units. After adjusting prices, the
solver can round the lower bound up to the next integer cost.
It restores the original quantities before checking the answer.

Equal prices can leave several products competing for the same
date. Let `D[t]` be the cheapest remaining adjusted cost from
date `t`. A batch covering dates `[t,u)` costs an extra
`batch(t,u) + D[u] − D[t]`. These differences are nonnegative
and telescope over a plan. The
[tie search](../src/pdlp/milp/flow/shared/price/columns/ties.rs)
spends the difference between the target and the price bound
on those extra costs and on unused capacity at positive prices.
It keeps only choices that respect production and stock limits
and can still fit the remaining products. It can stop after a
bounded search. Failure to find a whole-batch plan leaves other
solvers available. Only a checked feasible point matching a
valid lower bound closes the gap. This search has no Lean
optimality proof.

## Allocation counts

We repeated all [28,798 pairs](results/milp/horizons/allocations.tsv)
with the [counting allocator](milp-coordinates.md#allocation-counts)
and no time limit. Every repeated table was byte identical.
None of the 28,798 pairs increased requests, requested bytes or
peak live bytes. These counts include setup and the returned
point. They exclude parsing, stack space and allocator overhead.
The peak is the highest live total during one solve.

| Cases | Pairs | Allocation requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| New schedules including holdout | 10,702 | 11,885,641 → 1,402,085 | 114,769.66 → 2,507.17 | 17.13 → 2.27 |
| Earlier controls | 17,832 | 2,519,675 → 2,513,281 | 1,851.20 → 1,837.19 | 4.12 → 4.12 |
| Other public checks | 264 | 790,609 → 790,607 | 1,076.52 → 1,076.51 | 18.01 → 18.01 |
| All | 28,798 | 15,195,925 → 4,705,973 | 117,697.39 → 5,420.87 | 18.01 → 18.01 |

On the new schedules, 10,638 pairs used fewer allocations and
all 10,702 requested fewer bytes. Reusing the pricing workspace
avoids repeated allocations for changes in a product's orders.
The solver stores its stock and production links in two bytes
each. The larger savings come from avoiding LP setup and search.

The allocation probe can take more pivots inside a single LP
because there is no clock limit. On
[one long schedule](results/milp/horizons/heap-post-ties-long-mixed-prices.tsv)
the earlier solver returned `NumericalError` after 14,757 pivots.
In the [one-second run](results/milp/horizons/post-ties-long-mixed-prices.tsv)
it stopped at the LP limit after 1,413 pivots. The new solver
returned 1,947,663 in both measurements without an LP.

## Full sample

Both builds finished every model within one second in all
**201 trials per model**. We repeated the [previous 185](milp-purchases.md)
and added two fresh orders for each of eight forms. In total
there were 196 distinct combinations of form and order across
18 forms. Each trial had **24/24 audited passes** and
**23/24 supplied passes**. The sole difference remains the
[reference for `ic97_potential`](milp-sample.md#why-the-scores-differ).

| Trials | Supplied checks | Audited checks | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous 185 | 4,255 | 4,440 | 1,730,169 | 33,486,732 | 4,818.93 → 4,818.82 | 242.211 → 242.600 |
| Extra 16 | 368 | 384 | 149,783 | 2,819,244 | 414.36 → 414.32 | 22.215 → 22.207 |
| All 201 | 4,623 | 4,824 | 1,879,952 | 36,305,976 | 5,233.29 → 5,233.14 | 264.425 → 264.807 |

The 3,417 optimal and 1,407 infeasible outcomes agreed on
status, objective, bound, residual, LP count and pivot count
in every pair. The largest checked violation was `4.66e-10`.
Total time changed by 0.14%, with 2,414 faster and 2,410 slower
solves. The slowest solve fell from 0.821 to 0.793 seconds.
There is no clear sample speedup here. One model, `timtab1`,
accounted for 35,660,773 of the 36,305,976 pivots and 84.03
seconds in the new build.

## Wider controls

| 72-model panel | Supplied checks | Audited checks | Timeouts | Stronger / weaker bounds on common timeouts |
| --- | ---: | ---: | ---: | ---: |
| Original, five rounds | 280 | 300 | 60 | 15 / 10 |
| Mixed shifts | 56 | 60 | 12 | 3 / 3 |
| Mixed signed copies | 55 | 59 | 13 | 2 / 3 |
| Transferred costs | 51 | 54 | 18 | 4 / 3 |
| Transfers with other changes | 48 | 51 | 21 | 2 / 4 |

Both builds passed the same checks. Every original round held
56 supplied and 60 audited passes. At a one-second limit, two
runs can explore different numbers of nodes. Among the original
timeouts the weaker bounds occurred three times each on
`gen-ip002` and `mas76`, twice on `gen-ip054` and once each on
`mas74` and `neos17`. Incumbents were unchanged except for
`ran14x18-disj-8` with [mixed transfers](results/milp/horizons/wide-mixed-prices.tsv),
where the cost improved from 6,329 to 6,325. These comparisons
use a tolerance of `1e-8`, absolute or relative.

With a [64-LP limit](results/milp/horizons/fixed.tsv) both
builds reached 52 supplied and 56 audited passes. In
[reverse order at 32 LPs](results/milp/horizons/reverse.tsv)
both reached 51 and 55. Neither comparison lost a bound or
incumbent. The only change in work counts was on `neos-1396125`
at the 64-LP limit, from 21,947 to 21,916 pivots.

## Reproduce the comparison

The [run list](results/milp/horizons/runs.tsv) gives each
manifest, order, seed and budget. The [binary hashes](results/milp/horizons/binaries.sha256)
identify the release builds at `e884c7b7` and `6d16c04b`.
The CLI trials ran on December 31, 2026 on an Apple M5 Pro
with `direct`, one CPU thread, one second per solve and tolerance
`1e-8`. The two builds alternated first position. Solve times
exclude parsing and export. Instructions cover the process.
Other local jobs ran alongside some trials. No GPU ran these solves.

Use the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and set `runs=benchmarks/results/milp/horizons/runs.tsv` in
the [replay loop](milp-windings.md#reproduce-the-comparison).
Build both allocation probes from the same harness. The
`heap-post-` runs used [the extended probe](harnesses/milp_heap.rs)
at `f656b450` to record numerical stops. The earlier probe stopped
on a failure in the baseline. All 500 completed holdout pairs
from the earlier probe matched the extended probe byte for byte.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_horizons test_check_milp_forms \
  test_report_milp_forms.SavedComparisons.test_saved_horizons \
  test_report_milp_heap.HeapRecord.test_saved_horizons_heap
mise run bench-test
```
