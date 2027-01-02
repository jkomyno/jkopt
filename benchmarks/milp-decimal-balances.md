# Recovering a split balance with decimal charges

All [140 passes](results/milp/decimal-balances/passes.tsv) of the
24-model sample finished within one second per solve. They cover
133 distinct layouts. Each pass returned 17 optima and seven
infeasibility decisions, scoring 24/24 audited and 23/24 supplied.
The [two references for `ic97_potential`](milp-sample.md#why-the-scores-differ)
account for all 140 differences. Neither the references nor the
`1e-8` test changed.

## What failed

A [previous order](milp-lot-network.md#public-panels) of
`neos-3627168-kasai` represented one balance with three inequalities.
Each had the same 463 columns. The three coefficient vectors
differed only in sign and powers of two. A total had coefficients
12, 24 and 48, while some of the unit charges had fine decimal
values. Dividing by 12 would round a unit charge. Leaving the rows
in their original scales hid the equality from the inventory solver.

The [normalizer](../src/pdlp/milp/units.rs) now uses the exponent
of a simple coefficient independently of its odd factor. For those
three totals it can divide by 4, 8 and 16. The common odd divisor must
still divide every coefficient and finite endpoint exactly. A
one-bit difference keeps expressions separate. The solver declines
a scaling that would overflow or produce a subnormal value.

## Sample

| Passes | Supplied checks | Audited checks | LPs | Iterations |
| --- | ---: | ---: | ---: | ---: |
| 50 previous passes | 1,150 → 1,150 | 1,200 → 1,200 | 421,099 → 421,099 | 8,890,212 → 8,890,212 |
| 90 [combined rewrites](milp-combined.md#what-changes) | 2,069 → 2,070 | 2,159 → 2,160 | 757,002 → 756,572 | 15,709,648 → 15,689,279 |
| [15 fresh orders](results/milp/decimal-balances/untried.tsv) within those 90 | 345 → 345 | 360 → 360 | 125,714 → 125,714 | 2,531,313 → 2,531,313 |

The [recovered case](results/milp/decimal-balances/new.tsv) at
`472176381` timed out at 430 LPs and 20,369 iterations in the
baseline. The candidate closed it before the first LP in 4.57 ms,
at cost 988,585.62 with a maximum residual of `1.94e-10`. All
3,359 other pairs matched on status, cost, bound, residual, LPs
and iterations. Aggregate instructions fell 0.61%, with increases in
1,860 pairs. Solve time went from 157.96 to 157.02 seconds. The
slowest successful candidate took 0.559 seconds. This
comparison measures recovery on one layout. It gives little evidence
for a general speedup.

At one LP, [100 additional inventory orders](results/milp/decimal-balances/decimal.tsv)
and [another 48](results/milp/decimal-balances/later.tsv) passed in
both builds without an LP. The other 392 control pairs also closed
before the first LP.

## Compact panel

The [three original rounds](results/milp/decimal-balances/compact.tsv)
stayed at 61/72 supplied and 65/72 audited. Across
[two rewrites](results/milp/decimal-balances/timed-new.tsv) audited
results rose from 127 to 128 of 144. The seven persistent timeouts
remained. Both rewrites also timed out on
[`ran14x18-disj-8`](milp-transport.md#what-3712-means). Across the
37 paired timeouts incumbents matched, ten bounds improved, 13
weakened and 14 tied. Replaying all 72 distinct LP budgets without
a clock matched on status, point value, bound, residual and work.

With a 64-LP cap and the same clock, six compact layouts rose from
354 to 355 audited out of 432. One `ran14x18-disj-8` trial spent 165
extra iterations with a weaker bound. Its
[no-clock replay](results/milp/decimal-balances/heap-short-combined.tsv)
matched on work and bound.

## Heap measurements

None of the [1,351 pairs](results/milp/decimal-balances/allocations.tsv)
increased heap requests, bytes or peak live memory. Each measurement
repeated identically. At [64](results/milp/decimal-balances/heap-short-combined.tsv)
and [256 LPs](results/milp/decimal-balances/heap-combined.tsv) the
recovered order had previously stopped with a numerical error at
31 LPs. Both probes fell from 80,001 requests to 663 and from
482,234,661 bytes to 1,989,705. This single order accounts for most
of the 8.50% reduction in total bytes. The largest peak stayed at
25,300,518 bytes. The [wider delivery replay](results/milp/decimal-balances/heap-previous.tsv)
still reports a numerical error on `neos-4954672-berkel` at `337918289`
in both builds.

## Reproduce

The [manifest](results/milp/decimal-balances/runs.tsv) and
[digests](results/milp/decimal-balances/binaries.sha256) compare
`d377a9a8` with `8299700e`. The January 2 measurements used one
Apple M5 Pro CPU thread, binary64 and the `direct` release build.
No GPU was used. CLI instructions count parsing and export. Solve
times exclude them. Some measurements ran concurrently.

Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner to execute both binaries.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel sample --form combined --orders 472176381
mise run bench-test
```
