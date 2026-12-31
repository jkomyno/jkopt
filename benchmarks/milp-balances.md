# Moving costs through inventory and delivery networks

The [earlier price experiment](milp-charges.md#generated-models)
left 603 of 2,432 generated trials unfinished at one LP. All 603
now pass without an LP. Across the wider [set of trials](results/milp/balances/runs.tsv)
the solver matched **17,832 of 17,832** references, up from 9,532.
The comparison includes 4,388 generated models and two public ones,
each in several forms. It measures the effect of changes in the solver
on these families. Rewriting the same instance several ways adds
coverage of the input format while leaving its optimum unchanged.

## One LP per solve

| Inputs | Pairs | Passes before → after | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Earlier price tests | 2,432 | 1,829 → 2,432 | 631 → 0 | 103,141 → 0 | 71.47 → 57.64 | 1.173 → 0.524 |
| More prices on eight families | 1,872 | 249 → 1,872 | 1,658 → 0 | 1,102,661 → 0 | 216.66 → 42.62 | 9.273 → 0.276 |
| Reserves, groups and selections | 2,816 | 2,055 → 2,816 | 1,038 → 0 | 246,875 → 0 | 120.07 → 67.03 | 2.798 → 0.584 |
| Alternate constraints and copies | 1,800 | 1,347 → 1,800 | 493 → 0 | 338,568 → 0 | 100.79 → 42.12 | 3.109 → 0.318 |
| Shared lines and stock limits | 2,240 | 1,222 → 2,240 | 1,028 → 0 | 1,844,684 → 0 | 407.53 → 61.34 | 17.899 → 0.616 |
| Units and setup prices | 3,744 | 1,273 → 3,744 | 2,548 → 24 | 3,728,089 → 914 | 779.39 → 102.25 | 34.274 → 0.883 |
| Five families on new seeds | 2,208 | 1,174 → 2,208 | 1,071 → 8 | 1,071,445 → 360 | 268.55 → 59.47 | 11.721 → 0.531 |
| New reserve tests after the last repair | 512 | 256 → 512 | 256 → 0 | 34,328 → 0 | 37.61 → 16.83 | 0.975 → 0.182 |
| Two public models | 208 | 127 → 208 | 81 → 0 | 562,776 → 0 | 169.30 → 45.51 | 7.238 → 1.426 |
| **Total** | **17,832** | **9,532 → 17,832** | **8,804 → 32** | **9,032,567 → 1,274** | **2,171.36 → 494.82** | **88.460 → 5.340** |

All 8,300 earlier failures hit the LP limit. The current build
returned 17,279 optima and 553 infeasibility decisions. The largest
residual in original coordinates fell from `1.46e-9` to `1.17e-10`
or less. All 32 remaining LPs involve setup prices. Zero LPs still
includes model recognition, discrete search and checking the answer.

The [input generator](../scripts/check_milp_forms.py) calls each
family's own reference calculation. The tests vary coefficients,
capacities, connectivity, feasible sets and objective representations.
Of the 17,832 pairs, 11,016 actually transferred costs between columns.
Passes on those rose from 2,716 to 11,016. The rest were controls.
The public trials combine 26 orders with [four transformations](milp-charges.md#rewriting-the-objective)
per model. `tr12-30` rose from 52 to 104 passes and `supportcase20`
from 75 to 104.

The gains come mostly from avoiding LPs. Instructions increased
on 4,930 pairs and time increased on 5,218. On the 9,040 pairs
with identical status and work counts, process instructions fell
from 244.17 to 244.14 billion and solve time rose from 2.347 to
2.361 seconds.

## Inventory costs in the original units

A warehouse buys at four per unit today and seven tomorrow. Holding
a unit overnight costs one. The least expensive unit delivered
tomorrow costs five before setup charges. Subtract four times the
first balance and five times the second from the objective. Only
tomorrow's purchase carries a positive marginal price, now two.
The corresponding payments for demand move into the constant term.
Capacity limits and setup charges still affect the optimal order.

The [price calculation](../src/pdlp/milp/flow/prices.rs) repeats
this operation down each path in a common binary unit of account.
It accepts negative input prices when the resulting unit, storage
and setup charges are nonnegative and fit the integer ranges. A
charge on final inventory also has to pass. Other inputs can use
the general solver. The [device tests](../tests/flow.rs) check
the original and transformed prices against exhaustive solutions,
including an infeasible case. They cover CPU and `wgpu` execution.
All timed comparisons here use the CPU.

### Keeping only the changes of slope

Let `F(s)` be the least cost of ending the previous period with
`s` units. To deliver `d` and keep `t`, set `r = d + t`. Previous
stock lies between `r − capacity` and `r`. For a positive order,
the part of the cost that depends on `s` is `F(s) − unit_price × s`.
On any affine piece its minimum occurs at one end.

The [interval calculation](../src/pdlp/milp/flow/bands.rs)
compares three possibilities between successive changes of piece.

- Buy nothing and use `s = r`, avoiding the setup fee.
- Buy the full capacity and use `s = r − capacity`.
- Buy just enough to start at a previous piece boundary. All
  these choices have the same slope in `t`. Only the cheapest
  intercept matters.

The solver advances to the next integer crossing or boundary
and merges adjacent pieces with the same slope and intercept.
It reconstructs the stock levels backwards, scoring the endpoints
again. A fixed buffer holds 320 pieces. Running out of space leaves
the dense stock calculation available. A backward pass also removes
stock levels too low to cover future demand even at full capacity.

### Sharing a production line

A price for one busy date can move orders to another busy date.
A tie at the first date can leave both loads unchanged. When the
small stock search reaches its limit, the [price updates](../src/pdlp/milp/flow/shared/price.rs)
also try moving past the tie before pricing the next date.
Each trial recomputes the bound using the actual nonnegative prices.
For each product, the path cost includes the chosen price times its
load. Subtracting price times available capacity gives a lower
bound on every feasible plan. The decision to try a different price
can affect the amount of work. Only a checked plan and a closing
bound establish the optimum.

## Other balances

- [Delivery networks](../src/pdlp/milp/backlog/plan/prices.rs)
  use the signs of stock and shipment terms to separate suppliers
  from customers. Moving costs along each stock path restores
  the shipment prices. The original balances are checked again.
- [Depot routes](../src/pdlp/milp/depots/prices.rs) can shift
  charges by node potentials. A customer needs one arrival and
  one departure, so a charge common to all its arrivals or
  departures can go into the constant. An unsupported negative
  cycle prevents this reduction.
- [Group penalties](../src/pdlp/milp/proportional/model.rs)
  recover a symmetric charge from the mean of the two slack
  prices. Each job's remaining charge must be the same at every
  destination. [Selections](../src/pdlp/milp/reduce/singletons.rs)
  can substitute several priced private columns and reconstruct
  each from its own equation.
- A [cost cap](../src/pdlp/milp/eliminate.rs) can look unrelated
  to the objective after prices move. The solver checks that
  subtracting multiples of short equalities cancels the exact
  difference, including the constant and fixed columns.

## Allocation counts

We repeated every heap measurement from scratch. Each table
matched its repeat byte for byte. Across the 18,264 main pairs,
[none](results/milp/balances/allocations.tsv) used more allocations,
requested more bytes or reached a higher peak. The
[allocation counter](milp-coordinates.md#allocation-counts)
covers the solve, including the returned answer. Bytes are
cumulative across requests, and peak is the largest live total
in a single solve. Neither measures process memory. The heap
probe has an LP cap and no one-second timer. Its pivot counts
can differ from those of the CLI.

| Group | Pairs | Allocation requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| Generated | 17,624 | 19,339,711 → 2,473,488 | 49,495.97 → 1,454.06 | 6.66 → 0.74 |
| Two public models | 208 | 2,613,552 → 53,920 | 8,894.65 → 402.75 | 44.98 → 4.12 |
| Other public checks | 432 | 2,080,192 → 1,708,411 | 3,444.54 → 2,762.22 | 18.17 → 18.17 |

On the 17,832 targeted pairs, allocations fell 88.49% and requested
bytes fell 96.82%. Within the 2,432 original price tests, 1,138 pairs
used fewer allocations and requested fewer bytes. The rest were
unchanged. This comparison uses the more recent baseline, so it
does not measure net change from the original build in the
[earlier study](milp-charges.md#allocation-counts).

The 432 other checks use LP limits of 16, 32, 64 or 10,000.
Three repriced cases (`mad`, `tr12-30` and `supportcase20`)
went from 64 LPs to an optimum with no LP. The remaining 429
matched on status, value, bound, violation, LP count and pivots.

### A regression in sign recovery

During development, a new rule for transfers between depots
made two presentations of `neos-860300` hit the 16-LP cap.
Two overlapping assignments suggested conflicting signs for
the same edge. Following the first suggestion discarded useful
price information. The [sign recovery](../src/pdlp/milp/units/polarity.rs)
now collects both directions and uses an assignment only when
the suggestions agree. A constructed case with overlapping
permutations tests the conflict.

Two [additional pairs](results/milp/balances/heap-transfer-control.tsv)
compare the affected build `6e6b2c10` directly to the fix.
Peak live bytes fell from 170,568,394 to 18,171,044. Both cases
returned 3,201 without an LP. The main comparison above uses the
earlier stable build, which also solved those two cases.

## Full sample and wider checks

The [24-model sample](milp-sample.md) ran 113 times per model,
including five repeats of an existing form and order. The 108
distinct combinations span 18 forms. Sixteen of the 113 runs
used orders chosen after the last solver repair. They include
transfers, shifts, copied columns and combinations of these changes.

| Group | Pairs | Supplied checks | Audited checks | LPs | Pivots | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Earlier runs](milp-pivots.md#replaying-the-sample) | 2,328 | 2,231 | 2,328 | 915,755 | 18,294,021 | 137.445 → 137.359 |
| Additional runs | 384 | 368 | 384 | 151,842 | 3,103,395 | 24.643 → 24.490 |

Both builds agreed on status, objective, bound, residual and work
counts for all 2,712 pairs. The largest residual was below `2.49e-9`.
The only difference between the two scores remains `ic97_potential`.
An [independent proof](milp-sample.md#why-the-scores-differ) gives
3,942. The supplied reference lies outside the existing tolerance.
The two scores use the same solve.

Total time changed little, from 162.088 to 161.850 seconds.
`timtab1` accounted for 20,090,240 of 21,397,416 pivots. The
longest new solve took 0.594 seconds on that timetable with
[combined price changes](results/milp/balances/blind-mixed-prices.tsv).

| 72-model panel | Supplied passes | Audited passes | Timeouts | Stronger / weaker bounds on common timeouts |
| --- | ---: | ---: | ---: | ---: |
| Original, five rounds | 280 | 300 | 60 | 18 / 3 |
| Shifts and other changes | 56 | 60 | 12 | 5 / 1 |
| Signed copies and other changes | 55 | 59 | 13 | 7 / 0 |
| Transferred costs | 48 → 51 | 51 → 54 | 21 → 18 | 6 / 1 |
| Transfers and other changes | 46 → 48 | 49 → 51 | 23 → 21 | 6 / 2 |

The same 12 original inputs timed out in each of the five rounds.
The completed answers and counts of LPs and pivots held on all
three panels without price transfers. Among the common timeouts,
the weaker bounds occurred on `gen-ip054` twice and `mas76` once
in the original runs and `pk1` once after shifting. The incumbents
were unchanged. At [64 LPs](results/milp/balances/fixed.tsv)
both builds passed 51 supplied and 55 audited checks. Only
`neos-1396125` changed pivot count, from 22,124 to 22,118.

With [transferred costs](results/milp/balances/wide-prices.tsv),
`mad`, `tr12-30` and `supportcase20` went from timeouts to optima
without an LP. With [other changes too](results/milp/balances/wide-mixed-prices.tsv),
`mad` and `tr12-30` made the same gain. On each panel, three
optima passed only with the audited references for `ic97_potential`,
`neos-3754480-nidda` and `supportcase26`.

Among common timeouts, the bound on `neos-5140963-mincio` weakened
in both price panels. The combined changes also gave a weaker bound
on `gen-ip054`. On `neos-4954672-berkel` the lower bound rose by
10,338.70 while the best feasible cost rose by 39,920. No other
incumbent worsened. These comparisons use a wall clock limit.
They can change with the number of nodes explored in a second.

## Reproduce the comparison

The [run list](results/milp/balances/runs.tsv) names every panel,
seed, order, LP cap and pair of [release builds](results/milp/balances/binaries.sha256).
The main comparison uses `ee42a6a1` and `705cf6b2` on an Apple
M5 Pro on December 31, 2026. Each CLI ran on one CPU thread with
`direct`, one second per solve and tolerance `1e-8`. The order of
the two builds alternated. Timings exclude parsing and export,
while instructions cover the process. Other local tests ran
alongside parts of this comparison. Times can change under load.

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and use `runs=benchmarks/results/milp/balances/runs.tsv` in the
[replay loop](milp-windings.md#reproduce-the-comparison).
The two targeted tests below regenerate the references, check
the [pass counts](results/milp/balances/passes.tsv) and compare
the heap records. The full benchmark checks include these tests.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_report_milp_forms.SavedComparisons.test_saved_balances \
  test_report_milp_heap.HeapRecord.test_saved_balances_heap
mise run bench-test
```
