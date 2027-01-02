# Splitting a quantity across different units

On the 24-model MILP sample, changing the unit of some terms took
the earlier solver down to 58 audited passes in 480 trials. The
new build passed all 480. It used 95.1% fewer CPU instructions on
those inputs. On 720 trials in the previous layouts the two builds
agreed on every answer, residual, LP count and pivot count.

## What changes in the model

A producer can report purchases in cases and consumption in individual
items. Either variable can occur in an inequality, a balance or the
objective. For example, with `x = 12z`, charging 12 per case has
the same effect as charging one per item. A negative multiplier also
allows receipts and dispatches to use opposite signs.

The [converter](../scripts/mps_forms.py) moves a random, nonempty
subset of a column's terms into a second, free continuous variable.
It preserves the original domain and adds a defining equation. The
two layouts together added 97,880 variables across the sample trials.
Odd multipliers are limited to integer data that fit exactly.
[Checks](../scripts/check_milp_forms.py) invert each definition with
rational arithmetic on the parsed numbers and compare domains, rows,
objective and offset. A returned point must pass both formulations.
The mixed version also changes origins and signs, scales rows,
splits equalities and introduces slacks and an objective equation.

The [solver](../src/pdlp/milp/reduce/aliases.rs) finds a ratio from
the odd parts and binary exponents of two coefficients. It cancels
common factors when following a chain. A numerator and denominator
up to 255 fit beside the sign in each link. Only a free continuous
coordinate may disappear. Every remaining coefficient and price
must be representable exactly. A failed check gives the original
model back to the solver. An inconsistent cycle survives as a
constraint.

If either free variable could survive, neighboring terms and prices
can indicate common units. The temporary scores reuse the objective
buffer. On expansion, adjacent continuous values may straddle a price.
The solver tries to reproduce that price, accepts only the conservative
endpoint if it has to round, keeps the dual bound and rechecks the
original point and gap. The [inventory solver](../src/pdlp/milp/renewal/model.rs)
also adds the two charges for purchase and first use before comparing
the maintenance costs of retained units.

## Public sample

Each build ran on a single CPU thread with a one-second limit, swapping
which ran first. The ten orders per new layout include six used for
development and four held back until the code was committed. The
[run list](results/milp/conversions/runs.tsv) records all options.

| Layout | Pairs | Supplied checks | Audited checks | LPs | Pivots |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Different units](results/milp/conversions/sample-units.tsv) | 240 | 33 → 230 | 33 → 240 | 1,846,001 → 84,141 | 18,991,754 → 1,759,698 |
| [Mixed changes](results/milp/conversions/sample-mixed-units.tsv) | 240 | 25 → 230 | 25 → 240 | 1,310,716 → 84,225 | 15,895,383 → 1,786,371 |
| [Earlier layouts](results/milp/conversions/passes.tsv) | 720 | 690 → 690 | 720 → 720 | 252,783 → 252,783 | 5,368,257 → 5,368,257 |

Each of the 50 passes finished with 17 optima and seven infeasibility
decisions. The only difference between the two scores is
[`ic97_potential`](milp-sample.md#why-the-scores-differ). Its checked
optimum of 3,942 lies outside the tolerance of the supplied value.
The slowest solve took 0.365 seconds or less. The largest residual
of an accepted point was below 4.1 × 10⁻¹⁰.

Across the new layouts, 420 earlier runs timed out and two reported
numerical errors. Total solve time went from 426.63 to 19.65 seconds.
These totals include unfinished runs. Twenty cases used more LPs,
21 used more pivots and eight used more instructions. The earlier
layouts took 28.57 and 28.51 seconds, respectively.

## Wider controls

The 72-model panel includes cases still open at one second in their
original form. Under the new conversions the solver passed 128 of
144 audited checks at one second, up from nine. Total instructions
fell 84.42%. The two builds alternated which ran first.

| Layout and limit | Pairs | Supplied checks | Audited checks | LPs | Pivots |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Different units, 64 LPs](results/milp/conversions/compact-units.tsv) | 216 | 8 → 168 | 8 → 180 | 13,312 → 2,598 | 1,271,328 → 139,680 |
| [Mixed, 64 LPs](results/milp/conversions/compact-mixed-units.tsv) | 216 | 6 → 162 | 6 → 174 | 13,288 → 2,782 | 1,307,448 → 163,955 |
| [Different units, one second](results/milp/conversions/timed-compact-units.tsv) | 72 | 5 → 61 | 5 → 65 | 712,372 → 386,887 | 6,504,473 → 2,337,238 |
| [Mixed, one second](results/milp/conversions/timed-compact-mixed-units.tsv) | 72 | 4 → 60 | 4 → 63 | 513,503 → 332,142 | 5,421,056 → 2,022,744 |
| [Original, one second](results/milp/conversions/compact.tsv) | 216 | 183 → 183 | 195 → 195 | 1,156,893 → 1,153,887 | 6,826,344 → 6,806,040 |

At 64 LPs, the new conversions left 75 runs at the limit and three
numerical errors on `glass4`. All three mixed trials of
`ran14x18-disj-8` also reached that cap. Its separate one-second
trial used a different order and passed with the [existing numerical
caveat](milp-transport.md#what-3712-means). No pair used more LPs at
the fixed limit. Ten used more pivots and 24 used more instructions.

Seven models timed out on every original round and both new timed
layouts. They were `gen-ip002`, `gen-ip021`, `gen-ip054`, `mas74`,
`mas76`, `pk1` and `sp98ir`. In the mixed layout `neos-3754480-nidda`
also timed out and `glass4` reported a numerical error. On the original
panel, one timed bound improved, 11 weakened and nine tied within
`1e-8`. All incumbents agreed. The two versions agreed on every result
and work count in [216 trials at 64 LPs](results/milp/conversions/short.tsv),
[three longer trials](results/milp/conversions/closed.tsv) and the 38
distinct LP limits reached by the timed searches.

## Independent models

At a limit of one LP, the converter tests covered 944 pairs across
12 generator panels. Each generator supplies an independent answer.
The first comparison recovered 911 passes, taking the total from
30 to 941, including 12 infeasibility decisions. All 941 finished
without solving an LP. Three trials in one [purchase family](results/milp/conversions/purchases-units.tsv)
needed further work.

Those three cases all have a unit price in a private equation.
For example, eliminating `z` from `3z = 6x + 9y` can start with
the inexact rate `1/3`. Dividing the row first gives the exact
direct costs 2 and 3. The [follow-up](../src/pdlp/milp/reduce/singletons.rs)
tries this second order of operations if the common rate cannot
be represented. Each division, product and sum must be exact.
A rounded price or offset still disqualifies the projection.

The [purchase rerun](results/milp/bills/passes.tsv) includes all
128 original purchase trials, 672 further trials and 768 trials
reserved until the follow-up was committed. Passes rose from
125 to 128, 645 to 672 and 744 to 768, respectively. All 1,568
optima matched the [enumerator](../scripts/check_purchases.py).
Total LPs fell from 54 to zero and pivots from 2,420 to zero.
Instructions fell 0.45%. The new solve took longer in 748 pairs.

## Allocation counts

We repeated every [conversion](results/milp/conversions/allocations.tsv)
and [purchase](results/milp/bills/allocations.tsv) allocation run.
All tables matched byte for byte. Requested bytes include reallocations.
Peak is the most live memory used by any single solve in the group.

| Group | Pairs | Requests before → after | Bytes before → after | Peak bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| Converted sample, 64 LPs | 144 | 5,111,575 → 138,980 | 27,618,216,594 → 371,669,442 | 153,469,101 → 17,911,244 |
| Wider conversions, 64 LPs | 142 | 4,537,258 → 360,750 | 20,256,073,886 → 1,006,548,033 | 153,469,101 → 17,813,132 |
| Generated conversions, one LP | 944 | 1,757,249 → 87,289 | 5,467,150,461 → 87,569,048 | 5,146,912 → 589,204 |
| Earlier layouts and matched limits | 401 | 9,663,387 → 9,663,387 | 2,868,352,507 → 2,868,352,507 | 17,379,192 → 17,379,192 |
| Purchase follow-up, one LP | 1,568 | 135,359 → 123,775 | 59,519,659 → 54,927,013 | 63,362 → 53,378 |

Across the first three groups, four solves made more requests,
two requested more bytes and 44 had a higher peak. The largest
increase in requested bytes was on a mixed `neos-4954672-berkel`
trial, from 244,473,872 to 428,419,900. No allocation measure
increased in the last two groups. We omitted `cod105` from both
wider allocation layouts after stopping an earlier build still
working on the first relaxation after six minutes without a time
limit. It remains in the timed tables and in the 64-LP tables
with a one-second deadline.

## Two budgets and large private slacks

A repeated spending limit can use different units and look like a
second independent limit. The [product relaxation](../src/pdlp/milp/products/model.rs)
now compares cross products exactly. For proportional rows it keeps
the tighter original side, leaving space for a different restriction.
[On four layouts](results/milp/directions/passes.tsv) with 32 initial
and 32 further orders per layout, audited checks on
[`neos-3754480-nidda`](hillclimb.md#the-integral-optimum-of-neos-3754480-nidda)
rose from 228 to 256 of 256. LP solves fell from 28 to zero and
pivots from 9,000 to zero. Instructions fell 13.48%. The supplied
reference rejected all 256 results in each build. Both builds matched
all 448 [generated](results/milp/directions/extra-products.tsv)
and [weighted](results/milp/directions/extra-weighted-products.tsv)
product optima before the first LP.

Even if the optimum is known, the nearest binary64 value for a copy
can leave no representable slack within `1e-8`. The [reconstruction](../src/pdlp/milp/repair/lift.rs)
now completes private terms before enforcing the 64-direction limit
on the joint search. A two-term equality to an integer can free a
direction. When rounding the linked value leaves a gap, the solver
can try either neighboring float and recompute the affected slacks.
Every accepted point must pass the original rows and bounds and
preserve the objective.

| Mixed conversions of `glass4` | Paired trials | Checked before | Checked after |
| --- | ---: | ---: | ---: |
| [First orders](results/milp/directions/slacks.tsv) | 128 | 20 | 128 |
| [Additional orders](results/milp/directions/more-slacks.tsv) | 128 | 22 | 127 |
| [Fresh orders](results/milp/directions/fresh-slacks.tsv) | 256 | 25 | 255 |

The extra work raised instructions by 6.97% and total solve time
from 15.22 to 15.89 seconds. Neither build needed an LP. Orders
`190732816` and `297727766` still reported numerical errors.
On 1,133 [earlier stress tests](results/milp/directions/runs.tsv),
both builds returned the same 1,099 optima and 34 numerical errors.
No test needed an LP.

### Paired checks on the full panels

The same 50 passes in 43 distinct sample layouts and orders
returned [1,200/1,200 audited results](results/milp/directions/passes.tsv)
and 1,150/1,200 supplied matches in both builds. Every pass included
17 optima and seven infeasibility decisions. The residuals, objectives,
bounds, 421,149 LPs and 8,914,326 pivots matched. Solve time was
48.41 seconds before and 48.40 after and instructions rose 0.01%.
All 944 generated trials agreed with their independent references
before the first LP.

On the [original compact panel](results/milp/directions/compact.tsv),
all three rounds held at 61/72 supplied and 65/72 audited. The
same seven timed out in each. Six bounds strengthened, eight
weakened and seven tied. Incumbent objectives held. The [216
short](results/milp/directions/short.tsv) and [three longer](results/milp/directions/closed.tsv)
controls agreed on results and work counts.

At [64 LPs](results/milp/directions/compact-mixed-units.tsv),
mixed layouts improved from 174 to 177 audited passes across
216 trials. The other [216 conversions](results/milp/directions/compact-units.tsv)
held at 180. All three gains came from `glass4`. At the same LP
limit two `neos-4954672-berkel` pivot counts changed and one
`ran14x18-disj-8` bound weakened. Replaying those cases at
[64 LPs without a deadline](results/milp/directions/heap-timing-checks.tsv)
matched results, work and allocation counts.

At one second, [changing units](results/milp/directions/timed-compact-units.tsv)
held at 65/72 audited. [Mixing the changes](results/milp/directions/timed-compact-mixed-units.tsv)
improved from 63 to 65, recovering a numerical error on `glass4`
and a timeout on `neos-3754480-nidda`. The supplied checks now
accept 61/72 in both layouts. The remaining seven hit the deadline
in each. Their objectives held. Two bounds improved, seven weakened
and five tied.

At [all 66 distinct LP limits](results/milp/directions/allocations.tsv)
from timeouts in the three timed panels, both builds returned the
same result, objective, bound, residual, LP and pivot counts and
allocation measurements. Each allocation probe ran twice. The
repeats matched byte for byte.

| Allocation probes | Pairs | Requests before → after | Bytes before → after | Peak bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| `neos-3754480-nidda` | 256 | 120,209 → 72,404 | 199,429,015 → 127,102,936 | 796,732 → 203,095 |
| `glass4` | 512 | 65,321 → 66,166 | 339,981,405 → 345,369,549 | 359,520 → 359,520 |
| Extra generated products | 448 | 75,991 → 75,991 | 38,084,526 → 38,084,526 | 217,681 → 217,681 |

The remaining 1,665 pairs matched on all allocation measures.
Of the 512 `glass4` trials, 169 used more requests and bytes.
No peak went up across the full 2,881 pairs.

## Reproduce

On January 2 the runs used one Apple M5 Pro CPU thread, binary64,
release builds with `direct` and no GPU. Tolerance was `1e-8`.
Instructions and cycles include the full CLI process. Solve time
excludes parsing and export. Some diagnostic work ran concurrently.
The allocation probe counts the solver alone at a fixed LP limit.
Coverage and work counts describe these inputs and budgets.

Follow the [build instructions](milp-windings.md#reproduce-the-comparison).
The [conversion list](results/milp/conversions/runs.tsv) compares
`7cabb92c` with `8b2607ee`. The [purchase list](results/milp/bills/runs.tsv)
compares `8b2607ee` with `fded1b06`. Both record options, including
the orders, seeds and caps. The [first](results/milp/conversions/binaries.sha256)
and [second](results/milp/bills/binaries.sha256) sets of digests
identify the binaries. The [last list](results/milp/directions/runs.tsv)
and [digests](results/milp/directions/binaries.sha256) compare
`fded1b06` with `0d5b29d3`. To rerun a converted sample pass and the
saved-table checks, use

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel sample --form mixed-units --orders 333277603
mise run bench-test
```
