# MILP inventory under changes of formulation

A 300-period schedule cost **45,592** in all 39 trials after the change,
up from 12 passes. The solver found the schedule and its lower bound
before solving an LP. On 256 new production models in six forms each,
the count rose from **812 to 1,536 of 1,536**.

## Conditions

The [run list](results/milp/inventory/runs.tsv) and
[binary digests](results/milp/inventory/binaries.sha256) identify the
builds. The main comparison pairs `45e2eed5` with `8c98e2e2` on an
M5 Pro on December 30. Each CLI invocation used one CPU thread,
a one-second solver limit and tolerance `1e-8`. No GPU was involved.
The driver alternates which build runs first and retains timeouts
and rejected answers. Solve time excludes parsing and external
checks. Retired instructions cover the whole process.

Both builds passed all 216 audited checks on the sample and 207
against the supplied references. The only disagreement was
[`ic97_potential`](milp-sample.md#why-the-scores-differ). Across
[three orders twice](results/milp/inventory/sample.tsv) and
[three combined rewrites](results/milp/inventory/sample-mixed.tsv),
both used 94,204 LP relaxations and 1,713,116 pivots. Total solver
time went from 14.24 to 14.17 seconds and CPU instructions stayed
near 283.6 billion. The slowest new solve took 0.469 seconds.

## Recovering the model

The solver identifies production quantities by their setup constraints.
Their coefficients fix the orientation of a balance even when demand
is zero. A closed period can lose its setup coefficient when the MPS
writer drops a zero. The solver pairs those periods with remaining
switches only after matching every explicit setup. The accepted
prices are nonnegative, so a switch for zero production can stay off.

In a cumulative model each balance adds one quantity to the previous
prefix and has one other column for ending stock. Sorting by length
lets the solver check both conditions while reading the row. Differences
of successive right-hand sides give the demands. Separate billing
equations can have either sign. The solver expands their prices in
reverse dependency order and reconstructs every total before checking
the original point.

On `supportcase20`, three orders of each of 13 forms used a one-LP
cap. The old build handled [order alone](results/milp/inventory/rewrite-ordered.tsv),
[slacks](results/milp/inventory/rewrite-slack.tsv), an
[auxiliary objective](results/milp/inventory/rewrite-objective.tsv)
and [shifted domains](results/milp/inventory/rewrite-shifted.tsv).
It reached the LP limit in the other nine forms. The new
build matched the [independent integer bound](hillclimb.md#independent-bound-on-300-periods)
in every trial. The maximum row or bound violation was below
`1.5e-11`. Total pivots fell from 38,343 to zero and CLI instructions
from 60.09 to 7.90 billion. With the
[combined rewrite](results/milp/inventory/rewrite-mixed-shifted.tsv)
the median fell from 133.61 to 2.03 ms.

## Pricing before the stock table

Work backward from zero terminal stock. Suppose a period needs
`r` units for its demand plus the least stock needed for later periods.
Let `c` be production capacity and `u` the limit on opening stock.

1. The least opening stock is `L = max(0, r − c)`. If `L > u` the
   stock table can confirm infeasibility.
2. Every plan must produce at least `m = max(0, r − u)`. Charge that
   production, its setup when positive and the minimum carry.
3. Subtract the mandatory quantities from the balances. The remaining
   demand is `r − L − m`, which is nonnegative because `r ≤ u + c`.
   Relax the remaining capacity limits. An already paid setup is free
   for any additional order.

For any chosen open periods, each residual demand can use the
cheapest open supplier so far, counting holding charges. Each change of
supplier starts a new interval. The
[lower envelope method of Wagelmans, Van Hoesel and Kolen](https://doi.org/10.1287/opre.40.1.S145)
prices these intervals. The [implementation](../src/pdlp/milp/flow/intervals.rs)
stores the first integer price at which each candidate becomes cheaper.
It restores the mandatory quantities and checks every physical limit.
Only a feasible plan matching the lower bound can end the search.

The CPU tries the interval bound at widths of at least 32. If it
cannot certify the plan, the [stock table](lots.md) keeps only
levels that can be produced so far and consumed later. The row
offsets and moving minimum share one allocation. GPU kernels keep
their existing fixed stride. A unit test compares the bound, restored
plans and exact table to exhaustive transitions on 4,096 small
schedules, including infeasible ones.

## Generated models

The [reference calculation](../scripts/check_lot_flows.py) enumerates
all opening and closing stocks at each step. It uses neither the
interval bound nor the moving minimum. Each panel uses 32 fresh seeds
per family. Each row below includes two orders of the same 128 models.
The first panel varies horizon, storage up to 1,024 units, the form of
the balances and the use of accounting totals. The second varies
prices, intermittent demand and production bottlenecks.

| Panel and form | Passes before | After | Pivots before | After |
| --- | ---: | ---: | ---: | ---: |
| [Inventory, ordered](results/milp/inventory/inventory-ordered.tsv) | 256 | 256 | 0 | 0 |
| [Inventory, signed](results/milp/inventory/inventory-signed.tsv) | 107 | 256 | 8,864 | 0 |
| [Inventory, combined](results/milp/inventory/inventory-mixed-shifted.tsv) | 109 | 256 | 11,775 | 0 |
| [Prices, ordered](results/milp/inventory/stock-prices-ordered.tsv) | 214 | 256 | 12,195 | 0 |
| [Prices, signed](results/milp/inventory/stock-prices-signed.tsv) | 62 | 256 | 28,753 | 0 |
| [Prices, combined](results/milp/inventory/stock-prices-mixed-shifted.tsv) | 64 | 256 | 34,070 | 0 |

All new residuals were below `2e-12`. CLI instructions went from
125.84 to 34.25 billion. The new build retired fewer instructions
in 1,312 pairs and more in 224. Solve time improved in 1,241 pairs
and increased in 295. Many of the short cases take only tens of
microseconds.

### Isolating the price calculation

The intermediate build `b8dd5e6b` already recognized these schedules.
Both builds needed zero pivots throughout this comparison. With
[three public orders and five rounds](results/milp/inventory/pricing-public.tsv)
median time went from 790 to 130 µs. On the
[price panel](results/milp/inventory/pricing-tariffs.tsv) the median
fell from 33.35 to 20.96 µs. On the
[shorter inventory panel](results/milp/inventory/pricing-inventory.tsv)
it rose from 20.12 to 21.60 µs. These last two tests each used three
rounds of 96 models.

## Allocation counts

The [counting probe](milp-coordinates.md#allocation-counts)
measures Rust allocations inside a solve without a deadline. Total
requested bytes include repeated allocations over time. Peak live
bytes count the largest simultaneous use. All 807 pairs reproduced
byte for byte. No pair increased any of the three measures.

| Inputs | Pairs | Allocation requests | Total bytes requested | Peak live bytes |
| --- | ---: | ---: | ---: | ---: |
| [Combined public rewrite](results/milp/inventory/heap-rewrite.tsv) | 3 | 6,368,368 → 1,136 | 58,355,448,913 → 8,684,433 | 83,638,295 → 2,663,197 |
| [Original public model](results/milp/inventory/heap-public.tsv) per solve | 3 | 19 → 10 | 1,254,316 → 37,039 | 1,229,292 → 24,088 |
| [Generated schedules](results/milp/inventory/runs.tsv) | 704 | 58,836 → 55,555 | 48,279,566 → 33,730,412 | 198,673 → 169,153 |

The first row starts with `45e2eed5` under a one-LP cap. With
no deadline its feasibility heuristics did much more work
than in the timed comparison. They reached the node limit in every
order. On the [earlier 320-LP probe](results/milp/transport/heap-different.tsv)
the same solver requested 39.72 GB on seed 629413. The
[new probe at that limit](results/milp/inventory/heap-different.tsv)
requested 2.91 MB and stopped at 45,592 before the first LP.

The last two rows start at `b8dd5e6b`. Every generated pair had
identical objective, bound and pivot count. In one
[rewritten schedule](results/milp/inventory/heap-stock-prices-mixed.tsv)
the residual improved from `1.71e-13` to `1.42e-14` at cost 6,974.
The [24-model sample](results/milp/inventory/heap-sample.tsv)
used 52,835 allocation requests in both builds at 64 LPs.

## Wider controls

All three [timed rounds](results/milp/inventory/compact.tsv)
retained 53/72 supplied passes and 57/72 audited. Fifteen models
timed out in each round. The median bounds on `mas74` and `mas76`
weakened slightly. The [combined rewrite](results/milp/inventory/compact-mixed.tsv)
rose from 40 to 41 supplied passes and 42 to 43 audited. It left
28 timeouts and a numerical error on `glass4`. Its bounds weakened
on `assign1-5-8`, `gen-ip002`, `gmu-35-40`, `mas74` and `mas76`.

Every objective, bound and residual matched at the
[64-LP control](results/milp/inventory/fixed.tsv) and in two repeats
of each of 14 cases at larger matched caps. The
[run list](results/milp/inventory/runs.tsv) records those caps.
Only [`neos-1396125`](results/milp/inventory/repeat-neos-1396125.tsv)
varied in pivot count. The timed solver can interrupt heuristics
inside an LP budget.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/inventory/runs.tsv`.
The saved comparisons include 5,556 CLI records. The inventory
tests use NumPy to regenerate the reference objectives and HiGHS
to cross-check selected generated models.

```sh
mise exec -- uv run scripts/test_check_lot_flows.py
mise run bench-test
mise exec -- python3 scripts/prove_lots.py > "$OUT/plan.tsv"
cmp "$OUT/plan.tsv" benchmarks/results/climb/lot-proof.tsv
```
