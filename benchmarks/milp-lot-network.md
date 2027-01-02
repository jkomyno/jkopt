# Integer bounds on production networks

At a limit of one LP, [700 generated production trials](results/milp/lot-network/passes.tsv)
went from 12 to 700 accepted results. The solver proved 600 optima and
100 infeasible models before the first LP. The same change removed all
16,486 pivots in [63 rewrites of `dell`](results/milp/lot-network/chains.tsv).
The full sample still had a timeout in both builds.

## How the check works

Tightening a flow bound can imply a fractional lower limit on a lot
count. Rounding the count up immediately can force more flow in a
different row. [Root propagation](../src/pdlp/presolve.rs) alternates
row order and rounds integer bounds after each pass. It stops on
convergence, the round limit or the solve deadline. Compensated
sums protect small demands when removing a large contribution
from a row. The LP presolver still records its own explanations.

If all the cheapest variable endpoints work together, their cost
is both a bound and a feasible answer. The [endpoint check](../src/pdlp/milp/domains.rs)
borrows the bound arrays. When only one unpriced variable can
repair a row at its other endpoint, the solver tries it and checks
the entire point again. On failure it restores the bounds for search.

The [independent generator](../scripts/check_lot_network.py) builds
serial chains, assemblies, shared inputs, tight resource limits, long
chains and two signed versions. It computes the minimum quantities in
dependency order and rounds lot counts with integer arithmetic. Physical
costs and resource use are nonnegative, so any feasible solution uses
at least these quantities by induction. A resource limit below the sum
proves infeasibility. The generator accounts for the constant in each
reversed variable before checking the objective.

Twenty seeds gave 140 networks. Each ran in three orders and two
[combined rewrites](milp-combined.md#what-changes). LPs fell from
700 to zero and pivots from 19,420 to zero. Instructions fell 7.11%
in total but rose on 472 trials. Solve time fell from 0.229 to
0.127 seconds in total. The [other 472 generated trials](results/milp/lot-network/runs.tsv)
matched on status, cost, bound, residual and work. Both builds
returned 466 optima and six infeasibility decisions there.

## Public panels

Both builds used the same one-second deadline, checks and `1e-8`
tolerance. The supplied and audited references for
[`ic97_potential`](milp-sample.md#why-the-scores-differ) still differ.

| Sample comparison | Pairs | Supplied, both | Audited, both | LPs | Pivots |
| --- | ---: | ---: | ---: | ---: | ---: |
| [50 earlier passes](milp-conversions.md#paired-checks-on-the-full-panels) | 1,200 | 1,150 | 1,200 | 421,149 → 421,099 | 8,914,326 → 8,890,212 |
| [12 new combined orders](results/milp/lot-network/new.tsv) | 288 | 275 | 287 | 101,358 → 101,436 | 2,127,764 → 2,129,339 |

Across the 55 distinct layouts, `neos-3627168-kasai` at `472176381`
was the sole timeout. At the deadline the baseline had spent 360 LPs
and the candidate 450. At both of those limits without a clock, both
builds reported a numerical error at 31 LPs and 23,507 pivots. On the
1,487 completed pairs, LPs fell by 62, pivots by 27,457 and instructions
by 1.36%. All 62 improvements in LP count came from `dell`. A separate
[one-LP run](results/milp/lot-network/chains.tsv) over its 63 earlier
orders cut instructions by 82.94%. Together with a
[64-LP replay](results/milp/lot-network/heap-previous.tsv), this
covers both previous increases in [pivot count](milp-price-shifts.md#sample).

The [compact panel](results/milp/lot-network/compact.tsv) stayed at
65/72 audited and 61/72 supplied on three original rounds and
[one new rewrite](results/milp/lot-network/timed-new.tsv).
In the 28 paired timeouts incumbents matched. Eleven bounds improved,
seven weakened and ten tied. Replaying all 53 distinct LP budgets
without a clock matched on status, incumbent, bound, residual and work.
At 64 LPs with a clock, six compact layouts held 354/432 audited.
Two trials spent more pivots, 34 on `22433` and 57 on
`neos-4954672-berkel`. The [fixed-budget check](results/milp/lot-network/heap-short-combined.tsv)
matched on both. The earlier `berkel` numerical error at `337918289`
remains in both builds.

## Heap measurements

The [1,607 pairs](results/milp/lot-network/allocations.tsv) each
repeated identically. No pair increased in allocation requests, total
bytes or peak live bytes. This counts heap use during solving.

| Probes | Pairs | Requests | Bytes requested | Maximum live bytes |
| --- | ---: | ---: | ---: | ---: |
| Production networks | 350 | 62,938 → 25,021 | 31,798,284 → 7,830,839 | 242,660 → 55,412 |
| All probes | 1,607 | 13,044,673 → 12,662,030 | 10,036,367,792 → 9,899,077,806 | 25,300,518 → 25,300,518 |

## Reproduce

The [manifest](results/milp/lot-network/runs.tsv) and
[digests](results/milp/lot-network/binaries.sha256) compare
`9da6fb73` with `d377a9a8`. The January 2 measurements used one
Apple M5 Pro CPU thread, binary64 and the `direct` release build.
No GPU was used. CLI instructions count parsing and export. Solve
times exclude them. Some measurements ran concurrently.

Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner to execute both binaries.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" --panel lot-network \
  --orders original reverse 326883141 --nodes 1 --count 20 --seed 133410665
mise run bench-test
```
