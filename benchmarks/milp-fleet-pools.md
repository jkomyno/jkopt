# Sharing trucks across separate inventories

A truck can carry two products to the same customer for a single
fee. They may take up different amounts of room and come from
different stocks. A spare unit of one product cannot fill an order
for the other. The new [inventory tests](../scripts/check_fleet_horizons.py)
vary all three properties, including deliveries that must wait for
a later replenishment.

The solver proved **1,603 of 1,603 optima**, up from 331. The other
1,272 previous runs reached the LP limit. Each new solve finished
before simplex. The 210 [held-out rewrites](results/milp/fleet-pools/pools-unseen.tsv)
went from zero to 210 at a limit of one LP.

| Test family | Earlier optima out of 229 | New optima | LPs avoided | Iterations avoided |
| --- | ---: | ---: | ---: | ---: |
| Three stocks | 27 | 229 | 8,301 | 109,754 |
| Extra date | 30 | 229 | 9,580 | 139,276 |
| Two trucks | 120 | 229 | 3,151 | 38,389 |
| Partial units | 39 | 229 | 7,741 | 102,450 |
| Four stocks | 26 | 229 | 9,799 | 118,694 |
| Different volumes | 35 | 229 | 8,476 | 98,192 |
| Replenishment with different volumes | 54 | 229 | 6,626 | 80,828 |
| **Total** | **331** | **1,603** | **53,674** | **687,583** |

The 1,323 models produced 623 ordered trials, 280 with changed units
and 700 with simultaneous changes of units, bounds, costs, rows and
columns. The limits were one LP on 581 trials, 32 on 322, 64 on 616
and 512 on 84. Each pair used the same limit. CPU instructions fell
59.01% and total solve time fell from 4.709 to 0.477 seconds.
Both decreased in every pair. The largest violation was 1.54e−13.

## How to check the stock balances

For these models a truck takes at most one class of cargo. Within
a class, the solver tracks cumulative deliveries for each order.
A load increments those quantities, the use of each affected stock
and the truck volume. Bounds on cumulative use include every future
date, so a later shortfall can rule out a shipment today. Products
of different sizes share an exact unit of volume. The algorithm
keeps separate limits for stocks that could run short.

The [solver](../src/pdlp/milp/backlog/plan/vehicles/proof/space/horizon.rs)
shares a list of possible loads across consecutive trucks on the
same date only when capacity and every applicable fee agree.
Each truck keeps its own place in the schedule. The [reference
calculation](../scripts/check_fleet_horizons.py) enumerates legal loads
for both classes together, one truck at a time. It checks inventory
at the end of each date and computes the unpaid orders and delay
costs. Both the rewritten model and the original have to accept
the exported quantities and objective.

The [earlier controls](milp-fleet-inventory.md) still passed all
1,854 trials on 1,272 models with zero LPs and 109,199 iterations.
Instructions fell 0.07% overall and rose in 916 pairs. Total solve
time fell from 0.975 to 0.960 seconds and rose in 686 pairs.

## Recovering the actual loads

On 19 layouts of `neos-4954672-berkel`, the solver proved 2,612,710
in **41 LPs and 9,000 iterations**, down from 43 and 9,036.
It replays the stock priority order when those assignments fit.
For the class priced last, it saves the quantities from the
winning flow. A failed or interrupted trial cannot overwrite them.
The solver still checks the original vehicles, dates and bill.

| LP limit | Earlier proof count | New proof count | Earlier iterations per solve | New iterations per solve |
| ---: | ---: | ---: | ---: | ---: |
| [40](results/milp/fleet-pools/deliveries40.tsv) | 0/19 | 0/19 | 7,267 | 7,942 |
| [41](results/milp/fleet-pools/deliveries41.tsv) | 0/19 | 19/19 | 7,864 | 9,000 |
| [42](results/milp/fleet-pools/deliveries42.tsv) | 0/19 | 19/19 | 7,978 | 9,000 |
| [43](results/milp/fleet-pools/deliveries43.tsv) | 19/19 | 19/19 | 9,036 | 9,000 |

Each row combines 16 rewrites with [three input orders](results/milp/fleet-pools/heap-cutoff41.tsv)
at the corresponding limit. With 40 LPs both builds returned the
right cost. The lower bound improved from 2,587,380.27 to 2,593,328.10
but still fell short. Across [nine ordered solves](results/milp/fleet-pools/regular.tsv)
and [16 rewrites](results/milp/fleet-pools/deliveries512.tsv) at 512 LPs,
instructions fell 0.13% and rose in nine pairs. Solve time totaled
0.191 and 0.189 seconds and rose in ten pairs.

## Sample and wider controls

The [90 passes](results/milp/fleet-pools/passes.tsv) covered
83 different combinations of formulation and order. Both builds
reached **2,160/2,160 audited and 2,070/2,160 supplied**. This includes
[six new combinations](results/milp/fleet-pools/holdout.tsv).
The reference difference remains [`ic97_potential`](milp-sample.md#why-the-scores-differ).
The status, cost, bound, violation, LP count and iterations matched
across all 2,160 pairs. Each build used 757,701 LPs and 15,940,025
iterations. Instructions fell 0.01% overall and rose in 1,012 pairs.
Time totaled 99.32 and 99.19 seconds and rose in 954 pairs.

| Compact panel | Supplied, both builds | Audited, both builds |
| --- | ---: | ---: |
| [Three original rounds](results/milp/fleet-pools/compact.tsv) | 183/216 | 195/216 |
| [Two combined rewrites](results/milp/fleet-pools/timed-new.tsv) | 120/144 | 128/144 |
| [Three orders at 64 LPs](results/milp/fleet-pools/short.tsv) | 171/216 | 183/216 |
| [Three rewrites at 64 LPs](results/milp/fleet-pools/short-combined.tsv) | 166/216 | 178/216 |

The seven original timeouts were `gen-ip002`, `gen-ip021`, `gen-ip054`,
`mas74`, `mas76`, `pk1` and `sp98ir`. Both combined runs also timed
out on `ran14x18-disj-8`. Across 37 paired timeouts, nine lower
bounds worsened and one run on `ran14x18-disj-8` returned a worse
cost. At 64 LPs, its bound dropped 3.26 on order `640321859`.
The timed rewrites of `22433` changed by +21 and −10 iterations
and those of `neos17` by +37 and +40.

The [repeated heap runs](results/milp/fleet-pools/allocations.tsv)
have no clock limit. The solver outputs, LPs, iterations and memory
matched on all 73 distinct budgets observed in paired timeouts,
including their original forms and orders. All public probes outside
the delivery case matched at fixed work.

## Heap measurements

Every raw heap table matched a second run byte for byte. The
table totals the peak live bytes of the individual solves. It
measures requested heap memory, excluding the stack.

| Trials | Requests before → after | Bytes requested before → after | Sum of peaks before → after |
| --- | ---: | ---: | ---: |
| 1,603 new inventory trials | 4,787,832 → 241,992 | 3,129,735,990 → 231,542,849 | 368,865,517 → 102,274,634 |
| 171 public delivery probes | 359,305 → 357,461 | 585,620,041 → 558,826,215 | 243,799,548 → 243,087,326 |
| All 4,497 pairs | 20,498,267 → 15,950,583 | 12,701,724,770 → 9,776,681,231 | 2,243,744,147 → 1,976,384,678 |

All three measures fell on every new inventory trial. The largest
individual peak in that group fell from 665,616 to 126,902 bytes.
The 19 public delivery probes at 40 LPs each requested two more
allocations and 7,168 more bytes to reach the stronger bound.
No peak grew. The largest across all pairs stayed at 25,300,518 bytes.

## Reproduce

The [binary digests](results/milp/fleet-pools/binaries.sha256)
compare `ef5c9da2` with `47ff3f6e`. The [manifest](results/milp/fleet-pools/runs.tsv)
records the two binaries and all options per table. Each solve used
one Apple M5 Pro CPU thread, `direct` and binary64 on January 2.
Some suites ran concurrently. Instructions include parsing and
export. Solve times exclude both. None used a GPU. Follow the
[build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner for both builds.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" --panel fleet-pools \
  --count 30 --form combined --orders 97177341 --seed 81147811 --nodes 1
mise run bench-test
```
