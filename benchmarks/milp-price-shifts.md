# Recovering prices after changes of units and origins

The 24-model MILP sample reached 24/24 audited and 23/24 supplied
on [113 passes](results/milp/price-shifts/passes.tsv) at one second
per solve. That is 2,712 audited results and 2,599 supplied results
across 106 distinct layouts. Each pass contains 17 optima and seven
infeasible models. The [reference discrepancy for
`ic97_potential`](milp-sample.md#why-the-scores-differ) accounts for
the difference. Both score columns keep the same checks and `1e-8`
tolerance.

## What changed

Moving cost along an equality preserves the price of every feasible
point, including the contribution from its right-hand side. It can
hide which decision carries a cost. A change of units, a shifted
switch or a bill that combines several quantities can also make an
intermediate coefficient inexact.

- The [price recovery](../src/pdlp/milp/units/charges.rs) distinguishes
  private switches and quantities from shared flows. An isolated
  quantity can reveal the original price even if new slacks dominate
  a row. If several balances share the same flows, a small
  [elimination](../src/pdlp/milp/units/charges/shared.rs) streams their
  columns to propose the multipliers. The solver verifies the products,
  cancellations and offset exactly before using that proposal.
- The [coordinate changes](../src/pdlp/milp/units.rs) defer switch
  shifts that could round a price. Reversing the switch or canceling
  a common charge can make the remaining translation exact.
- [Schedules](../src/pdlp/milp/schedule.rs) can record a signed total.
  [Inventory models](../src/pdlp/milp/flow/cyclic.rs) can cancel a
  price against a bill coefficient before dividing quantities.
  A [bounded total](../src/pdlp/milp/units/ordered.rs) can supply an
  exact price for each switch. Reconstruction still checks the
  original objective, bounds and rows.

## Sample

The [combined rewrite](milp-combined.md#what-changes) changes costs,
units, origins and row and column order together. The 63 orders
included 311,994 copies, 97,849 price transfers and 116,636 shifts of
variables other than switches. The runner checks the inverse changes
with rational arithmetic and scores points in both coordinate systems.

| Cases | Pairs | Supplied checks | Audited checks | LPs | Pivots |
| --- | ---: | ---: | ---: | ---: | ---: |
| [50 earlier passes](milp-conversions.md#paired-checks-on-the-full-panels) | 1,200 | 1,150 → 1,150 | 1,200 → 1,200 | 421,149 → 421,149 | 8,914,326 → 8,914,326 |
| All 63 combined orders | 1,512 | 1,448 → 1,449 | 1,511 → 1,512 | 532,239 → 529,935 | 11,253,425 → 11,061,719 |
| [Last 12 of those 63](results/milp/price-shifts/unseen.tsv) | 288 | 276 → 276 | 288 → 288 | 101,018 → 100,792 | 2,093,939 → 2,074,685 |

All 50 earlier passes matched on status, objective, bound, residual,
LPs and pivots. The [missed order](results/milp/price-shifts/holdout.tsv)
of `neos-3627168-kasai` now closes without an LP. That order and
13 on `qnet1` account for all reductions in LPs. The last 12 orders
were drawn after the solver commits. Their instruction count fell
2.10%. Orders of these 24 models test sensitivity to representation.
They do not measure performance on new model families.

Across the 63 combined orders, LPs fell 0.43%, pivots 1.70%,
instructions 4.03% and solve time from 71.72 to 68.31 seconds.
Instructions rose in 1,036 pairs. [Fixed limits](results/milp/price-shifts/heap-delta-leaves.tsv)
confirmed fewer pivots on the [three previous increases](milp-combined.md#sample-with-a-one-second-limit).
One other sample order, `dell` at `65534886`, rose from 242 to 255
pivots. Another `dell` order on the compact panel rose from 268 to
271.

On 12 independent control panels, both builds returned 466 optima
and six infeasibility decisions before the first LP. The panels
include inventory, purchases, schedules, renewals and depot choices.

## Compact panel

| Budget and layout | Pairs | Supplied checks | Audited checks |
| --- | ---: | ---: | ---: |
| [Original, three one-second rounds](results/milp/price-shifts/compact.tsv) | 216 | 183 → 183 | 195 → 195 |
| [Combined, one second, 15365891](results/milp/price-shifts/timed-compact-combined.tsv) | 72 | 54 → 61 | 57 → 65 |
| [Combined, one second, 374957524](results/milp/price-shifts/timed-held-compact.tsv) | 72 | 52 → 60 | 56 → 64 |
| [Combined, one second, 337918289](results/milp/price-shifts/timed-unseen-compact.tsv) | 72 | 52 → 60 | 55 → 64 |
| Combined, 12 orders at 64 LPs | 864 | 579 → 654 | 617 → 702 |

Seven models timed out on every timed layout. They were `gen-ip002`,
`gen-ip021`, `gen-ip054`, `mas74`, `mas76`, `pk1` and `sp98ir`.
Two combined layouts also timed out on [`ran14x18-disj-8`](milp-transport.md).
On the fresh one its incumbent improved from 5,647 to 4,641.
For timeouts in both builds, the original rounds had four stronger
bounds, eight weaker and nine tied within `1e-8`. The combined rounds
had seven stronger, seven weaker and nine tied. On all 86 distinct
LP limits from those pairs the runs without a clock matched on status,
objective, bound, violation, LPs, pivots and peak bytes.

Across the 12 orders with a 64-LP limit, the 85 gains came from
`enlight8`, `enlight_hard`, `markshare_4_0`, `neos-5140963-mincio`,
`neos-911970` and `pigeon-08` on all 12, `noswot` on ten and `qnet1` on
three. There were no losses. The new build reached the cap 162 times.
LPs fell 33.00%, pivots 31.73% and instructions 12.06%. Fourteen
pairs used more pivots. Only `dell` at `977450117` used more on the
[matching replay without a clock](results/milp/price-shifts/heap-delta-panel.tsv).
A time limit can change the search even before it expires.

## Heap measurements

The [allocation probe](results/milp/price-shifts/allocations.tsv)
ran twice per build without a time limit. Every repeat matched byte
for byte. The peak columns show the largest live allocation total
in any one solve.

| Cases and LP limit | Pairs | Allocation requests | Bytes requested | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| [Sample, 128](results/milp/price-shifts/heap-combined.tsv) | 528 | 832,213 → 562,781 | 2,134,783,810 → 1,707,366,542 | 18,285,912 → 18,285,912 |
| Compact, 64 | 288 | 1,152,424 → 862,335 | 4,116,240,884 → 2,765,215,005 | 18,267,424 → 18,267,424 |
| [Nine selected models, 512](results/milp/price-shifts/heap-charged.tsv) | 72 | 2,761,463 → 133,038 | 10,979,680,894 → 235,102,103 | 16,098,092 → 2,295,060 |
| [Schedules and inventory, 1](results/milp/price-shifts/heap-subtotals.tsv) | 48 | 33,670 → 21,536 | 156,765,352 → 59,061,243 | 6,319,714 → 1,324,702 |
| Independent controls, 1 | 472 | 61,617 → 61,665 | 69,594,725 → 69,593,817 | 727,676 → 727,644 |

Four more sample cases closed at 128 LPs. Of the 528 pairs,
77 requested more bytes and 22 had higher peaks. On the compact
panel at 64 LPs 28 more closed, 39 requested more bytes and 13
had higher peaks. Both builds reported a numerical error in the
[same no-clock case](results/milp/price-shifts/heap-unseen-compact.tsv)
of `neos-4954672-berkel` at `337918289`. A targeted replay confirmed
it at 25 LPs and 34,075 pivots. The timed candidate reached the
optimum in 206 LPs and 18,697 pivots with the full one second.

The nine selected models were chosen for previous timeouts or
extra work. At 512 LPs the candidate closed 72/72 compared with
10/72. Five `neos-4954672-berkel` trials took more pivots to finish
than the baseline had used at its limit. Eight peaks rose.

## Reproduce

The [manifest](results/milp/price-shifts/runs.tsv) and
[digests](results/milp/price-shifts/binaries.sha256) compare
`fa190c41` with `9da6fb73`. The January 2 measurements used one
Apple M5 Pro CPU thread, binary64 and the `direct` release build.
No GPU was used. CLI instructions count parsing and export. Solve
times exclude them. Some measurements ran concurrently.

Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner to execute both binaries.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel sample --form combined --orders 337918289 885938399 683787217
mise run bench-test
```
