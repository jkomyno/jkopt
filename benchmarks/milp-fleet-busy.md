# Sharing trucks when delivery dates fill up

jkopt proved **1,910 of 1,910 optima**, up from 819. All 1,091
previous failures reached the LP limit. Every new solve finished
before simplex. Across the 1,910 paired trials CPU instructions
fell 70.20% and solve time fell from 10.123 to 0.910 seconds. The
two measures rose on 20 and 65 trials respectively.

| Schedules | Earlier optima | New optima | LPs avoided | Iterations avoided |
| --- | ---: | ---: | ---: | ---: |
| [Competing loads](../scripts/check_fleet_horizons.py) | 635 | 1,280 | 112,077 | 1,317,054 |
| [One discounted truck](../scripts/check_fleet_discounts.py) | 184 | 630 | 5,408 | 782,979 |
| **Total** | **819** | **1,910** | **117,485** | **2,100,033** |

We used 1,658 models across 14 families. There were 792 trials in
different orders, 322 with changed units and 796 with simultaneous
changes to bounds, prices, units, rows and columns. Two groups used
new seeds with all these changes and a limit of one LP. On the
[240 competing loads](results/milp/fleet-busy/crowd-unseen.tsv)
the count of proven optima rose from 68 to 240. On the
[204 discount trials](results/milp/fleet-busy/reserve-holdout.tsv)
it rose from zero to 204. Every answer passed on both the original
and rewritten rows. The largest violation was below 3.14e−12.

## What makes a smaller table possible

On a busy date, hold every order but one fixed. More of the last
order can only increase the load and stock usage. Once an amount
fails, all larger amounts fail too. The [calendar](../src/pdlp/milp/backlog/plan/vehicles/proof/space/horizon.rs)
varies the order with the most possible quantities fastest and prices a contiguous prefix of feasible quantities. It
keeps separate limits for stock, orders and cumulative truck space.
The reference enumerates both classes of cargo together at each
date, including replenishments, different unit sizes and fees.

If a separate regular truck can always carry an entire class for
the same fee as any alternative regular truck, only shared capacity
needs a table. The [solver](../src/pdlp/milp/backlog/plan/vehicles/proof/space/dedicated.rs)
checks the available stock too. It records just one occupied bit
when even the two smallest strictly profitable quantities cannot fit
together. One stop can then take as much as possible and later
deliveries can shrink. The reference enumerates regular visit dates,
splits discounted capacity between customers in whole units, and
tries both classes on each date.

The [3,457 earlier trials](milp-fleet-pools.md) on 2,595 models
all retained their optima, with zero LPs and 109,199 iterations.
Total instructions fell 0.30% and rose in 1,608 pairs. Solve time
rose from 1.453 to 1.458 seconds and rose in 1,994 pairs.

## Pricing the regular trucks

On 19 layouts of `neos-4954672-berkel`, proofs of 2,612,710 went
from **41 LPs and 9,000 iterations to 28 LPs and 8,767 iterations**.
Before pricing a pooled flow, the solver checks which whole stops
fit on each of the two regular trucks. It also offers a regular
service plan when discounted slots are scarce. It retains short
lists while finding the best visits. A full pricing pass is still
needed for the bound.

| LP limit | Earlier cost | New cost | Earlier bound | New bound | Earlier iterations | New iterations |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [8](results/milp/fleet-busy/deliveries8.tsv) | 2,674,920 | 2,674,920 | 2,564,831.71 | 2,567,433.35 | 229 | 304 |
| [16](results/milp/fleet-busy/deliveries16.tsv) | 2,674,920 | 2,674,920 | 2,576,830.67 | 2,584,165.01 | 236 | 2,855 |
| [24](results/milp/fleet-busy/deliveries24.tsv) | 2,674,920 | 2,612,710 | 2,584,165.01 | 2,586,222.37 | 3,282 | 6,769 |
| [27](results/milp/fleet-busy/deliveries27.tsv) | 2,621,801 | 2,612,710 | 2,585,332.67 | 2,593,328.10 | 5,522 | 7,709 |
| [28](results/milp/fleet-busy/deliveries28.tsv) | 2,621,801 | 2,612,710 | 2,585,332.67 | 2,612,710 | 5,632 | 8,767 |
| [40](results/milp/fleet-busy/deliveries40.tsv) | 2,612,710 | 2,612,710 | 2,593,328.10 | 2,612,710 | 7,942 | 8,767 |
| [41](results/milp/fleet-busy/deliveries41.tsv) | 2,612,710 | 2,612,710 | 2,612,710 | 2,612,710 | 9,000 | 8,767 |

Each row includes 16 rewrites and [three input orders](results/milp/fleet-busy/heap-cutoff28.tsv).
Costs are medians. At 8 and 16 LPs both builds returned the same
cost on each pair, ranging from 2,657,414 to 2,757,636 by layout.
The earlier build still had that spread at 24 LPs.
Instructions increased at limits from 8 through 34, by up to 27.40%
at 16. Over [nine ordered solves](results/milp/fleet-busy/regular.tsv)
and [16 rewrites](results/milp/fleet-busy/deliveries512.tsv) at 512 LPs,
instructions fell in every pair, by 2.49% overall. The two builds
took about 0.181 seconds each across the 25 solves. Time rose in 11.

## Sample and wider controls

The [96 passes](results/milp/fleet-busy/passes.tsv) covered
89 different combinations of formulation and order. Both builds
reached **2,304/2,304 audited and 2,208/2,304 supplied**, including
[six new combinations](results/milp/fleet-busy/another.tsv).
The reference difference remains [`ic97_potential`](milp-sample.md#why-the-scores-differ).
Status, cost, bound, violation, LP count and iterations matched
across all 2,304 pairs. Each build used 808,136 LPs and 16,986,483
iterations. Total instructions changed by less than 0.01% and rose
in 1,073 pairs. Time totaled 112.718 and 112.734 seconds and rose
in 1,161 pairs.
| Compact panel | Supplied, both builds | Audited, both builds |
| --- | ---: | ---: |
| [Three original rounds](results/milp/fleet-busy/compact.tsv) | 183/216 | 195/216 |
| [Two combined rewrites](results/milp/fleet-busy/timed-new.tsv) | 120/144 | 128/144 |
| [Three orders at 64 LPs](results/milp/fleet-busy/short.tsv) | 171/216 | 183/216 |
| [Three rewrites at 64 LPs](results/milp/fleet-busy/short-combined.tsv) | 166/216 | 178/216 |

The seven original timeouts were `gen-ip002`, `gen-ip021`, `gen-ip054`,
`mas74`, `mas76`, `pk1` and `sp98ir`. Both combined runs also timed
out on `ran14x18-disj-8`. Across 37 paired timeouts, 11 lower
bounds worsened. On order `337918289` the cost for `ran14x18-disj-8`
rose from 4,641 to 5,647. Replaying all 72 distinct timeout budgets
at fixed LP counts reproduced identical answers and work across
builds. The timed rewrites of `22433` changed by −27 and −49
iterations and those of `neos17` by −110 and +9. At 64 LPs
`22433` used 46 fewer iterations on one rewrite.

## Heap measurements

Every raw heap table matched a second run byte for byte. The peak
column sums peak live bytes over individual solves. These counts
measure requested heap memory and exclude the stack.

| Trials | Requests before → after | Bytes requested before → after | Sum of peaks before → after |
| --- | ---: | ---: | ---: |
| 1,910 new schedules | 5,878,932 → 243,848 | 4,752,480,173 → 457,357,065 | 605,544,410 → 259,190,122 |
| 304 public delivery probes | 636,099 → 631,214 | 1,062,013,749 → 1,008,844,401 | 431,978,537 → 429,755,169 |
| All 6,539 pairs | 22,229,718 → 16,587,811 | 15,046,670,626 → 10,697,168,858 | 2,780,306,879 → 2,431,299,263 |

Every new schedule requested fewer bytes, down 90.38% overall.
Two trials made two more requests each. One [trial at one LP](results/milp/fleet-busy/heap-crowd-holdout.tsv)
used 20,588 more peak bytes and proved the optimum. The largest
peak among new schedules fell from 4,231,334 to 314,976 bytes.

On the public delivery case, completing both proofs saved five
requests, 12,896 bytes and 3,328 peak bytes per solve. At 16 LPs
each layout used five more requests and 225,184 more bytes. Five
peaks rose by up to 4,213 bytes. At 24 LPs each layout used 2,976
more bytes. The largest peak across all pairs stayed at 25,300,518.

## Reproduce

The [binary digests](results/milp/fleet-busy/binaries.sha256)
compare `47ff3f6e` with `f4616f7d`. The [manifest](results/milp/fleet-busy/runs.tsv)
records the two binaries and all options per table. Each solve used
one Apple M5 Pro CPU thread, `direct` and binary64 on January 2.
Some suites ran concurrently. Instructions include parsing and
export. Solve times exclude both. None used a GPU. Follow the
[build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner for both builds.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" --panel fleet-busy \
  --count 30 --form combined --orders 18724027 --seed 23715522 --nodes 1
mise run bench-test
```
