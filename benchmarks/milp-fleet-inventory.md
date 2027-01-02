# Delivery schedules with scarce stock

At the same LP limits, jkopt closed 1,854 of 1,854 generated trials,
up from 390. The new build solved every trial before the first LP.
These are 1,272 generated models in 1,784 layouts. Some layouts
ran at more than one limit. Of the 1,854 trials, 1,194 combined
changes to the units, balances, objective and column layout.

| Cases | Trials | Optimal before | Optimal after | LPs before | Iterations before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Same-day deliveries](results/milp/fleet-inventory/day.tsv) | 330 | 33 | 330 | 5,372 | 128,245 → 0 |
| [Opening stock, three to five dates](results/milp/fleet-inventory/stock.tsv) | 1,140 | 133 | 1,140 | 53,309 | 1,349,749 → 64,089 |
| [Six to eight dates](results/milp/fleet-inventory/extended-combined.tsv) | 160 | 0 | 160 | 160 | 173,946 → 45,110 |
| [Earlier delivery controls](results/milp/fleet-inventory/fleet-combined.tsv) | 224 | 224 | 224 | 0 | 0 → 0 |
| **Total** | **1,854** | **390** | **1,854** | **58,841** | **1,651,940 → 109,199** |

Links in the table give examples. The [manifest](results/milp/fleet-inventory/runs.tsv)
lists all orders and caps. The 1,464 incomplete solves hit the LP limit.
Of all trials, 670 allowed only one LP. CPU instructions fell 78.59%,
cycles 72.38% and aggregate solve time fell from 14.51 to 0.99 seconds.
There were 136 individual increases in instructions and 136 increases in
solve time. The maximum residual after the change was below `1.8e-11`.

## Why these schedules need no LP

The [same-day generator](../scripts/check_same_day.py) sets the delay
penalty per unit of volume above the cost of all regular visits. Fix the
visits and vehicle classes. The remaining flow problem has an integral
optimum in volume units. Delaying one such unit would cost more than
serving everyone. The reference enumerates subsets of customers to put
on the cheaper vehicle each day.

The [solver](../src/pdlp/milp/backlog/plan/vehicles/proof/space/daily.rs)
uses a weaker condition. For each date it drops the stock restrictions
and charges at least today's delay for orders left unfilled. If a
subset overfills the cheaper vehicle, the excess must pay at least
the lowest delay rate per unit in the subset. The bound closes the
problem only if a schedule on the actual vehicles attains it and
passes the input checks. Zero iterations here still entails work,
including up to 255 nonempty subsets per class per day.

The [stock reference](../scripts/check_fleet_stock.py) varies
order dates, penalties, product volumes, available stock, prices and
customers. Each regular vehicle can carry all the stock of its class.
For each assignment of the discounted vehicle, it tries all subsets of
dates for each customer. It then distributes integer quantities of stock
by dynamic programming. Both references derive costs independently of
the solver and its returned schedules.

The [pricing search](../src/pdlp/milp/backlog/plan/vehicles/proof/master.rs)
uses prices for scarce resources. With one scarce resource a proposed
price gives both a bound and the change in that bound per unit of price.
The search uses intersections of these lines to propose new prices.
It checks each bound with integer arithmetic. Pricing one customer's
orders between consecutive visits avoids listing every calendar.
The search drops an expensive regular visit when the cheaper vehicle
is assigned to the class and can carry its entire load. A fixed
calendar can allocate stock to orders in descending order of savings.
If the resulting loads fit, no flow LP is needed.

## A public case with tighter trucks

All [nine ordered runs](results/milp/fleet-inventory/regular.tsv) and
[16 combined rewrites](results/milp/fleet-inventory/deliveries512.tsv)
of `neos-4954672-berkel` closed at 2,612,710 under a 512-LP cap.
Each used 43 LPs and 9,036 iterations, down from
[59 and 13,184](milp-fleet-tariffs.md). Counts include pricing and
packing work. Instructions fell 16.31% and cycles 12.84% across the
25 solves. Solve time fell from 259 to 209 ms in total. Every solve
used fewer instructions and less time. Three used more cycles. The
maximum residual stayed below `6.35e-10` in the new build.

The search reuses prices across restricted calendars. It avoids
scheduling an idle discounted truck twice by requiring one class to
use every discounted date assigned to it. The other class can
leave its dates idle. The lower bound for splitting a stop matters
only on dates where a single regular vehicle might lack space.

| LP cap | Closed on 16 rewrites, before → after | New feasible cost | New lower bound |
| ---: | ---: | ---: | ---: |
| [42](results/milp/fleet-inventory/deliveries42.tsv) | 0 → 0 | 2,612,710 | 2,593,328.10 |
| [43](results/milp/fleet-inventory/deliveries43.tsv) | 0 → 16 | 2,612,710 | 2,612,710 |
| [44](results/milp/fleet-inventory/deliveries44.tsv) | 0 → 16 | 2,612,710 | 2,612,710 |
| [48](results/milp/fleet-inventory/deliveries48.tsv) | 0 → 16 | 2,612,710 | 2,612,710 |
| [55](results/milp/fleet-inventory/deliveries55.tsv) | 0 → 16 | 2,612,710 | 2,612,710 |
| [64](results/milp/fleet-inventory/deliveries64.tsv) | 16 → 16 | 2,612,710 | 2,612,710 |

At 42 LPs even the original layout [stops short](results/milp/fleet-inventory/heap-cutoff42.tsv).
The improved costs alone do not prove optimality. At 48 the new proof
takes 746 more iterations per solve than the earlier incomplete result.

## Sample and wider controls

Across [84 sample passes](results/milp/fleet-inventory/passes.tsv) in
77 layouts, all 2,016 audited checks passed and 1,932 passed with
the supplied values. The difference is [one reference](milp-sample.md#why-the-scores-differ).
Statuses, costs, bounds, residuals, LPs and iterations matched exactly.
Total CPU instructions rose 0.09% and solve time rose 0.47%. These
measurements provide no evidence of a speedup on the sample.

The [three original compact rounds](results/milp/fleet-inventory/compact.tsv)
remained at 65/72 audited and 61/72 supplied. Seven cases timed out.
[Two combined layouts](results/milp/fleet-inventory/timed-new.tsv) also
timed out on [`ran14x18-disj-8`](milp-transport.md) and held 128/144
audited and 120/144 supplied. At 64 LPs the [three orders](results/milp/fleet-inventory/short.tsv)
and [three rewrites](results/milp/fleet-inventory/short-combined.tsv)
held 361/432 audited and 337/432 supplied.

On the 37 timeouts, costs matched and ten bounds improved, twelve
weakened and fifteen tied within `1e-8`. On `472176381` at 64 LPs the
transport case also took 114 extra iterations and had a weaker bound.
Iterations varied on `22433`, `aligninq` and `neos17`. Without a clock,
both builds gave identical results and work at all 73 distinct timeout
budgets, on [the short rewrites](results/milp/fleet-inventory/heap-short-combined.tsv)
outside the delivery model and on [two](results/milp/fleet-inventory/heap-tied-rewrites.tsv)
[further checks](results/milp/fleet-inventory/heap-tied-budgets.tsv).

## Heap measurements

In [2,856 pairs](results/milp/fleet-inventory/allocations.tsv),
no run increased requests, bytes or peak live memory. Requests fell
37.69% and bytes 62.37%. The largest peak stayed at 25,300,518 bytes.
Every probe repeated exactly. LPs fell 1.98% and iterations 10.00%.
The 110 increases in iterations came from opening stock (61) and
the public delivery model (49). The only three increases in LPs
were on `337918289`, where the old build reported a numerical error
after 25 LPs at caps [42](results/milp/fleet-inventory/heap-deliveries42.tsv),
[43](results/milp/fleet-inventory/heap-deliveries43.tsv) and
[44](results/milp/fleet-inventory/heap-deliveries44.tsv).

## Reproduce

The [binary digests](results/milp/fleet-inventory/binaries.sha256)
compare `1614fc90` with `ef5c9da2`. The runs used one Apple M5 Pro
CPU thread per solve, `direct` and binary64 on January 2. Some tests
ran concurrently. Instructions include parsing and export. Solve
times exclude both. None used a GPU. Follow the
[build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner for both binaries.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" --panel extended-stock \
  --count 15 --seed 2778293 --form combined --orders 688203069 --nodes 1
mise run bench-test
```
