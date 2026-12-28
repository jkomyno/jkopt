# Set covers with many more demands than choices

On `iis-glass-cov`, the [fifth replay](regressions.md#fifth-full-replay)
showed how an unfinished relaxation can lower the reported bound at
the deadline. The input has 214 binary choices and 5,375 demands.
The original solver found a cost of 25, with a bound of 14.04777 in
the original order. Three of five runs of `5687162` stopped with a
bound of 14. At the [completed work limits](orion.md#finishing-the-current-relaxation-on-iis-glass-cov)
the stronger bound was already available.

## Returning to the weakest branch

A root LP cost near 13.46 rounds up to 14. In a diagnostic run,
fixing the first split to zero gave 13.94440 and fixing it to one
gave 14.04777. The search reached 15 after pricing
the latter branch and both children of the former. A search that
followed each path to a leaf first reached that point at node 49.

Two changes separate the cost of the best feasible cover from the
proof of its quality.

- `3dab7fc` tries exchanging sets longer than the 128-row pricing
  limit when the first relaxation leaves a fractional solution and a
  gap. Each move scores available sets from the uncovered demands.
  The original constraints check every returned point, including
  extra capacity rows ignored during exchanges.
- `63c29e5` reuses the bounded queue for binary partitions when this
  search has a cover and skips sibling probes. Both children of each
  split compete with the other open bounds. The queue limits the number
  of rows held across saved column bases as well as its number of entries.

In the [public runs](results/repair/cover-public.tsv), `points` compares
`5687162` with `3dab7fc` and `queue` compares `3dab7fc` with `63c29e5`.
At one and five nodes the first change lowered all 30 costs to 21,
with unchanged bounds. It added 36.83% and 17.33% to median paired
time at those limits. The second change kept the cost at 21 in all
45 pairs and strengthened every bound. At 49 nodes the bound rose
from 15 to 16 and median paired time fell 23.53%.

The `both` rows compare `5687162` with `63c29e5` directly. Each
line below covers 15 alternating pairs across original, reversed
and shuffled order (seed 741607). Fixed node caps had a three-second
ceiling. Every point had zero violation in the original model.

| Limit | Cost before → after | Bound before → after | Median gap before → after | Median time before → after | Median paired time change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 node | 24–25 → 21 | 14 → 14 | 44% → 33.33% | 76.56 → 102.91 ms | +37.51% |
| 5 nodes | 24–25 → 21 | 14 → 15 | 44% → 28.57% | 165.86 → 184.06 ms | +12.50% |
| 49 nodes | 24–25 → 21 | 14–15 → 16 | 40% → 23.81% | 1.039 → 0.947 s | −9.78% |
| 50 nodes | 24–25 → 21 | 15 → 16 | 40% → 23.81% | 1.077 → 0.963 s | −11.42% |
| 1 second | 23–25 → 21 | 14–15 → 16 | 37.5% → 23.81% | 1.000 → 1.000 s | 0.00% |

All timed calls reached the time limit. **The reported cost matches
the published optimum, but the bound still leaves a gap.** Median
nodes at the deadline rose from 49 to 54.

## Checking order dependence

The `orders` rows cover 60 additional row and column permutations at
five nodes. Costs fell and bounds rose from 14 to 15 on every one.
The first 24, starting at seed 142713, also served for development.
Of those, 23 reached 21 and one reached 22. Of the next 36, starting
at 741763, 32 reached 21 and four reached 22. Median paired time
rose 12.32% and 12.72% respectively.

The [pilot data](results/repair/cover-pilot.tsv) use the first 24
shuffles. The first three stages compare trial builds with `5687162`.
Running 4,096 exchanges before the root solve (`before-root`) reached
21 in 21 cases but charged that work even on easy covers. Waiting
for the root and allowing 32 visits per column (`per-column`) reached
21 in 23 cases. Budgeting up to the largest number of removal and
insertion pairs, ⌊n²/4⌋ (`pair-budget`), also reached 21 in 23 cases.
The last stage (`gains`) compares two versions of that budget.
Accumulating scores from the missing rows instead of scanning each
long set kept all outcomes and cut median paired time by 9.28%.
The retained search also caps visits to the gain buffer and checks
for cancellation at each exchange.

## Known optima

The [generator](../scripts/check_set_covers.py) builds distinct
demands over 14 to 16 choices. A planted cover ensures feasibility.
An independent enumeration prices combinations directly and stops
at sizes where purchases cannot improve the best price. The
[tests](../scripts/test_check_set_covers.py) compare this answer
with HiGHS after permuting the input.

The [generated trials](results/repair/tall-covers.tsv) use unit
and weighted prices. The first two comparisons use seeds 936270
through 936278, three input orders and three rounds. The fresh
comparison uses 27 seeds beginning at 482430, three orders and
one round. Each entry below includes 162 pairs at the stated cap.
Every reported point passed the original constraints. All 162 proofs
at 500 nodes held in each comparison.

| Stage | Feasible at 1 node | Optimal cost at 1 node | Proofs at 5 nodes | Nodes at 500 | Median paired time at 500 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `points` | 69 → 162 | 69 → 153 | 66 → 90 | 3,543 → 2,283 | −1.00% |
| `queue` | 162 → 162 | 153 → 153 | 90 → 93 | 2,283 → 2,160 | −23.33% |
| `fresh`, `5687162` → `63c29e5` | 63 → 162 | 61 → 145 | 67 → 87 | 2,925 → 1,821 | −28.25% |

The early work has a cost. On the fresh set, median paired time
rose 22.83% at one node and fell 0.51% at five nodes. At the latter
cap 21 proofs were gained and one was lost. Five costs rose, and
one bound weakened on the lost proof. All six cases used weighted
prices. These failures motivated the small-cover calculation.

## Pricing small subsets

With at most 20 binary choices, `c59716c` checks all subsets when
the full table fits in 4 MiB and uses at most 16 bytes per input
nonzero. It recognizes positive integer prices and unit demands
without side constraints. For each demand, the complement of the
sets that cover it is the largest selection that misses it. Every
subset of that complement is also invalid.

One table propagates these exclusions and adds each purchase cost.
Before processing a choice, selections differing only in that choice
have the same cost so far, unless one has already been excluded.
A miss with the choice included implies a miss without it. The
reverse implication need not hold. At the end every valid entry has
its full price. The solver checks the cheapest selection against the
original model. It discards the table if the calculation stops early.

The [subset replays](results/repair/cover-subsets.tsv) compare
`63c29e5` with `c59716c` on the original generated inputs (`previous`)
and the group with the six setbacks (`weighted-controls`, both price
types). A third group (`fresh`) compares `5687162` with `c59716c` on
27 new seeds from 463371, with shuffle 884939. All 1,458 calls on
`c59716c` proved the exact optimum before branching, with zero point
violations. Each cell below covers 162 pairs.

| Group | Proofs at one node | Proofs at five nodes | Nodes at 500 | Median paired time at 500 |
| --- | ---: | ---: | ---: | ---: |
| Previous | 54 → 162 | 93 → 162 | 2,160 → 0 | −96.97% |
| Earlier weighted losses and unit controls | 57 → 162 | 87 → 162 | 1,821 → 0 | −97.20% |
| Fresh | 39 → 162 | 69 → 162 | 2,667 → 0 | −98.42% |

On the [214-choice control](results/repair/cover-stable-records.tsv),
all 45 pairs between `63c29e5` and `c59716c` matched in cost, bound
and gap. The cost was 21 throughout. Bounds were 15 at five nodes
and 16 at 49 nodes and one second.

## Above the original table limit

[Wider covers](results/repair/cover-wide.tsv) check the same search
without a subset table. They have 21 to 23 choices with unit prices
or integer prices from 4 to 6. The baseline is `5687162` and the later
build is `c59716c`. The `widepilot` group used demands of length 5 to 9.
It proved 42 of 54 cases in the first node with either build. Only one
bound changed at five nodes, an improvement.

The retained generator (`7458079`) draws demands of length 7 to 11.
All costs matched in each pair at all three limits. The groups below
had 54 and 108 pairs per limit.

| Group | Proofs at one node | Proofs at five nodes | Better / tied / worse bounds at five | Nodes at 500 | Median paired time at 1 / 500 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `broadcover` | 24 → 24 | 36 → 37 | 10 / 44 / 0 | 386 → 386 | +14.99% / −4.99% |
| `broadfresh` | 48 → 48 | 65 → 66 | 30 / 77 / 1 | 998 → 980 | +13.33% / −7.24% |

The second group gained two proofs and lost one at five nodes.
On weighted seed 586589 in reverse order, both builds reached 21
but the bound fell from 21 to 20. All 162 pairs finished with the
exact answer within 500 nodes.

## One bit per selection

`6c165f0` packs the 64 possible selections of the first six sets into
one word. Each word belongs to one selection of the remaining sets.
Within a word the bits are ordered by price, with ties broken by mask.
A demand rules out a bit if both parts of the selection miss it. As
before, we propagate each miss to subsets. The first unmarked bit is
the cheapest feasible way to complete that word. Scanning the words
in Gray code order changes only one purchase price at each step.
The solver checks the cheapest point in the original problem and
returns no proof if the scan is interrupted.

The table still uses at most 4 MiB. A second limit allows 32 bytes
per input nonzero, up from 16, so sparse inputs can skip the scan.
At 23 sets the table needs 1 MiB. At 25 sets it reaches the limit.
The [unit checks](../src/pdlp/milp/set_cover.rs) compare price and
tie-breaking against all selections on 144 small inputs. An
[integration test](../tests/milp.rs) covers 21 choices with
expensive sets on both sides of the split.

In the [trials](results/repair/cover-packed.tsv), `pack-one`
compares `c59716c` with a pilot that summed the selected prices in
each word. At one node it cut median paired solve time 94.69% on 162
wider cases (`quick`) and 18.55% on 162 smaller ones (`light`).
`pack-two` compares this pilot with the Gray code scan. On the same
two groups time fell another 23.78% and rose 0.71% respectively. Both
versions proved the same optima.

The `pack-last` groups compare `c59716c` with `6c165f0`. All
1,944 new calls proved the exact cost before branching, including
the earlier loss on reversed seed 586589. Every point had zero
violation. The timings are median paired changes in solve time and
exclude reading the file.

| Group | Pairs per cap | Earlier proofs at one node | Earlier nodes at 500 | Time at 1 / 500 |
| --- | ---: | ---: | ---: | ---: |
| `seed` | 162 | 72 | 1,158 | −95.90% / −96.94% |
| `wide` | 108 | 48 | 980 | −95.97% / −97.29% |
| `fresh` | 162 | 66 | 996 | −96.09% / −97.34% |
| `small` | 162 | 162 | 0 | −17.70% / −16.24% |
| `former` | 162 | 162 | 0 | −16.82% / −17.49% |

## Reproduction

Build both release CLIs with `direct,threads`. For the `both` rows
set `before` to `5687162` and `after` to `63c29e5`. The public runner
uses one thread and a tolerance of 1e-8.

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/orion-local.tsv \
  --panel orion --names iis-glass-cov --node-limit 5 \
  --seconds 3 --rounds 5 --order 741607
```

Omit `--order` for the original layout and use `reverse` for the other
one. Test caps 1, 5, 49 and 50 and use `--node-limit 1000000000 --seconds 1`
for the timed test. For the additional permutations use `--rounds 1`
with the seeds above. A new order requires an explicit node cap.
The extra runs alternated which solver went first by seed. The command
starts each new invocation with the baseline.

For generated panels, set the binaries to the two builds listed in
each comparison, with `build=0` for the earlier one.

```sh
mise exec -- uv run --no-project scripts/check_set_covers.py \
  "$before" "$after" --suite unit --nodes 1 5 500 --seed 936270 \
  --count 9 --orders original reverse 142713 --rounds 3
```

Repeat with `--suite weighted`. For the fresh comparison, use
`--count 27 --seed 482430 --orders original reverse 435275 --rounds 1`.

For the wider sets compare `5687162` and `c59716c` with
`--suite wide-unit` and `--suite wide-weighted`. Run one round
with `--seed 864585 --count 9 --orders original reverse 961253`
and another with `--seed 586575 --count 18 --orders original reverse 726341`.
To reproduce the earlier `widepilot` on the first group, change
the size test on the randomly drawn masks from 7–11 to 5–9 inclusive.

For `pack-last` compare `c59716c` with `6c165f0`. Use the same price
suites and the following options. Run all three caps on the wide
groups and `--nodes 1 500` on the small ones.

| Group | Suites | Seed | Count | Shuffle | Rounds |
| --- | --- | ---: | ---: | ---: | ---: |
| `seed` | wide | 864585 | 9 | 961253 | 3 |
| `wide` | wide | 586575 | 18 | 726341 | 1 |
| `fresh` | wide | 981570 | 27 | 348495 | 1 |
| `small` | small | 936270 | 9 | 142713 | 3 |
| `former` | small | 482430 | 27 | 435275 | 1 |

The `quick` and `light` pilots used the `seed` and `small` rows
respectively at one node. Each layout group includes the original
order, its reversal and the listed shuffle.
