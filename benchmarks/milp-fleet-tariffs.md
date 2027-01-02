# Sharing trucks under a fixed LP budget

On `neos-4954672-berkel`, all 25 complete solves
across 19 layouts reached the same optimum of 2,612,710 with maximum
residual below `6.35e-10`. This includes [nine ordered trials](results/milp/fleet-tariffs/regular.tsv) and
[16 combined rewrites](results/milp/fleet-tariffs/deliveries512.tsv).
Each solve fell from 206 LPs to 59 and from 18,697 iterations to 13,184.
Aggregate CPU instructions fell 24.98%, cycles 19.51% and solve time
from 305 to 221 ms. Each individual solve used fewer instructions.
The evidence for these savings comes from one model.

## Pricing and reuse

The [delivery solver](../src/pdlp/milp/backlog/plan/vehicles/proof.rs)
recognizes charges for stops, order balances, stock pools and vehicles
that cannot carry both classes of goods. It tries partitions of truck
capacity between the two classes. Prices for scarce resources let
customers plan independently. Subtracting the value of all available
capacity gives a lower bound. The small packing LP suggests prices.
The solver recomputes the bound using nonnegative integer prices.

* When a stop disappears, customers can still use their later stops.
  Bound the lost savings by pricing the additional delay on every
  earlier order. A stop that costs too much even under this optimistic
  estimate can be skipped. Send a second plan to the packing LP so
  the first need not become too expensive before its replacement appears.
* A class with no reservations can reuse completed flows for the
  same stops. With enough stock, independent deliveries that fit
  together also attain a bound without a flow solve.
* For two trucks, compare each load with its best other stop.
  Sort once by the saving per unit of volume. Filling each truck
  fractionally in this order bounds every partition. Test just one
  orientation of each split.
* Revisit the two most competitive stored price vectors. Change
  one price at a time to the value of the first unit that would
  displace another. Recompute the bound for all orders before
  using it to reject a plan.
* After finding a plan, reserve up to two LPs to reconstruct the
  loads. If the search stops, retain a lower bound on the unexamined
  assignments and check the candidate against the input model.

## Short budgets

| LP cap | Accepted on 16 rewrites, before → after | New feasible cost | New lower bound |
| ---: | ---: | ---: | ---: |
| [48](results/milp/fleet-tariffs/deliveries48.tsv) | 0 → 0 | 2,612,829 | 2,585,332.66… |
| [55](results/milp/fleet-tariffs/deliveries55.tsv) | 0 → 0 | 2,612,710 | 2,586,222.36… |
| [64](results/milp/fleet-tariffs/deliveries64.tsv) | 0 → 16 | 2,612,710 | 2,612,710 |
| [512](results/milp/fleet-tariffs/deliveries512.tsv) | 16 → 16 | 2,612,710 | 2,612,710 |

At 55 LPs the point is optimal, but the proof is incomplete. One
baseline run at this cap timed out before using its full budget.
At 64 LPs the baseline spent 99,164 iterations before stopping.
The candidate used 210,944 across all 16 solves and finished them
all, while CPU instructions fell 94.99%. Reported iterations
include pricing passes and packing tests as well as pivots.

The [64-LP heap runs](results/milp/fleet-tariffs/heap-deliveries64.tsv)
use no clock. On order `337918289` the baseline reported a numerical
error after 25 LPs. The other 15 stopped at the LP limit. All 16
closed with the new method. Total bytes requested fell from
3,149,017,661 to 62,466,945. Peak live memory fell from 13,246,535
to 1,718,685 bytes. The two shorter caps also returned checked
points on the order with the numerical error.

## Controls

All [66 sample passes](results/milp/fleet-tariffs/passes.tsv)
across 59 layouts held 24/24 audited and 23/24 supplied. The
[reference discrepancy](milp-sample.md#why-the-scores-differ)
for `ic97_potential` accounts for the difference. Status, value,
bound, residual, LP count and iterations matched on all 1,584
pairs. Total instructions rose 0.011%. The slowest solve with
the new method took 0.490 seconds.

All 560 generated cases closed without an LP in both builds. They
cover [shared stops](results/milp/fleet-tariffs/fleet.tsv),
[volumes](results/milp/fleet-tariffs/volume.tsv),
[stock changes](results/milp/fleet-tariffs/horizon.tsv),
[longer calendars](results/milp/fleet-tariffs/long-fleet.tsv) and
[rescaling](results/milp/fleet-tariffs/scaled-fleet.tsv). They check
that smaller exact methods still work. They say little about the
speed of the pricing search on new problems.

On the 72-model compact panel, all [three original rounds](results/milp/fleet-tariffs/compact.tsv)
remained at 61/72 supplied and 65/72 audited. [Two rewrites](results/milp/fleet-tariffs/timed-new.tsv)
held 120/144 and 128/144. Across 37 paired timeouts all incumbents
matched. Fifteen bounds improved, ten weakened and twelve tied.
At all 73 distinct LP budgets reached by these timeouts, the
two builds matched on results and work without the clock.

At 64 LPs the [three orders](results/milp/fleet-tariffs/short.tsv) and
[three rewrites](results/milp/fleet-tariffs/short-combined.tsv) rose
from 331 to 337 supplied and 355 to 361 audited out of 432. All six
gains came from the delivery case. Total iterations grew 14.06%,
while instructions fell 7.65%. On order `472176381`,
`ran14x18-disj-8` spent 25 more iterations and returned a weaker
bound. At the full budget `neos17` took 205 more iterations on that
order. Replays without a clock matched both work and bounds on
[the first](results/milp/fleet-tariffs/heap-short-combined.tsv) and
[the second](results/milp/fleet-tariffs/heap-tied-budgets.tsv).

Across [1,359 heap pairs](results/milp/fleet-tariffs/allocations.tsv),
no measurement increased requests, bytes or peak live memory. Requests
fell 16.54% and bytes 57.54%. The maximum peak stayed at 25,300,518
bytes. Only the delivery model changed. Of its 79 pairs, 38 used
more iterations and three used more LPs. Each probe repeated exactly.

## Reproduce

The [manifest](results/milp/fleet-tariffs/runs.tsv) and
[digests](results/milp/fleet-tariffs/binaries.sha256) compare
`8299700e` with `1614fc90`. The January 2 measurements used one
Apple M5 Pro CPU thread, binary64 and the `direct` release build.
No GPU was used. CLI instruction counts include parsing and export,
while solve times exclude them. Some measurements ran concurrently.
Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner to execute both binaries.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel compact --only neos-4954672-berkel \
  --form combined --orders 337918289 --nodes 64
mise run bench-test
```
