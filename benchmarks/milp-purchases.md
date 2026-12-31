# Buying capacity in whole lots

The solver reached all **19,344 optima** on the
[generated purchasing trials](results/milp/purchases/passes.tsv)
without solving an LP. The earlier solver reached 4,177 at a limit
of one LP per solve. On the public network `qnet1`, constraints
link purchases across resources. The solver now closes the gap
within 32 LPs on all 72 layouts, up from zero.

## Generated orders

| Family | Pairs | Passes before → after | Earlier LPs | Earlier pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Menus, bundles, routes and price tiers | 7,680 | 0 → 7,680 | 7,680 | 367,590 | 192.93 → 163.99 | 3.405 → 1.073 |
| Larger networks | 3,024 | 0 → 3,024 | 3,024 | 465,983 | 133.51 → 79.27 | 4.259 → 0.809 |
| Signed routes and overlapping counts | 2,880 | 662 → 2,880 | 2,218 | 53,205 | 63.09 → 59.61 | 0.664 → 0.281 |
| Allowances, fees and credits | 2,880 | 1,533 → 2,880 | 1,372 | 20,711 | 62.08 → 58.50 | 0.556 → 0.250 |
| Returns and transfers | 2,880 | 1,982 → 2,880 | 1,012 | 12,720 | 61.60 → 58.30 | 0.498 → 0.244 |
| Total | 19,344 | 4,177 → 19,344 | 15,306 | 920,209 | 513.21 → 419.66 | 9.382 → 2.657 |

Of the 4,177 earlier successes, 4,038 needed no LP. The other
139 finished at one LP. All 15,167 misses reached the LP limit.
Peak violation across returned points fell from `4.55e-13` to
`1.14e-13`. There were 764 pairs with more process instructions
and 146 with more solve time. The totals include these pairs.

There are 618 underlying models across 23 families. The first
480 each ran in 38 forms and orders. A further 138 came from
six new seeds per family starting at `912557`. Each ran twice
with mixed prices, mixed complements, mixed copies and expanded
rows. Passes on those 1,104 trials rose from 248 to 1,104 and
LPs fell from 856 to zero. Rewrites test the same problem under
changes of coordinates, signs, row structure and ordering.
They do not count as additional independent models.

[One generator](../scripts/check_purchases.py) enumerates routes
and every combination of available lots, including buying excess
capacity. A directed cycle uses capacity without reducing cost,
so simple routes suffice for these inputs.
[The other](../scripts/check_signed_orders.py) checks complete
bit vectors against the signed counts and combines feasible
vectors with every purchase quantity. The
[generator test](../scripts/test_check_milp_forms.py) also solves
two rewrites per family with HiGHS and compares all 46 answers
to the independent references.

## Exact costs for partial selections

A chosen option consumes capacity on one or more resources. An
offer supplies `s` units at a cost of `c` per lot, up to `h` lots.
For each resource the [solver](../src/pdlp/milp/purchases.rs)
keeps the minimum cost `P(t)` to cover **at least** `t` units.
The initial table has `P(0) = 0` and infinite cost elsewhere.
Split `h` into batches of 1, 2, 4 and so on, ending with the
remaining quantity. Every count from 0 to `h` is a subset sum
of the batches. For each batch of size `q` update in descending
order of `t`.

```text
P(t) ← min(P(t), P(max(0, t − q·s)) + q·c)
```

Keeping the table at each offer boundary lets the solver recover
a matching order in reverse. All resources share a flat buffer
capped at 16,384 cells. A partial selection pays only the current
load, less any allowance, and the fees already forced. Extra
demand can never lower the table price.

For a negative fee the cost of excluding the option is charged
when it can no longer be selected. A bit that reduces every load
it touches can be complemented. A bit that increases one load and
reduces another gets two alternatives with a requirement to choose
exactly one. This keeps both load changes nonnegative during search.
The solver rounds an integral row's upper limit down before
complementing. A shortage of one floating point step must survive
the coordinate change.

The compact search keeps up to 128 options and 128 count rows in
bit masks. Suppose a violated count requires at least `d` of `m`
available options. Branch on the first selected one among the
first `m − d + 1`. Each branch excludes its predecessors, so the
branches cover every completion without duplication. Once all
counts hold, extra purchases cannot help. Unclaimed discounts
can still help, so the search continues on those options.

## Combining groups

For larger inputs the [group search](../src/pdlp/milp/purchases/groups.rs)
separates components of the count rows before pricing their shared
loads. This path requires unpriced choices. It can discard extra
choices when a subset satisfies every count and uses no more
capacity. Components can also describe
[signed trails](../src/pdlp/milp/purchases/groups/trails.rs).
If every bit has two incidences and just two equations require
an unmatched unit each, pair opposite signs in every row. Each
feasible selection contains a trail between the two unmatched
ends. The remaining cycles can be dropped. A row can occur twice
with opposite signs. Pruning by row alone would lose valid trails.

To bound unfinished groups, give resource `j` the integer rate
`a_j = min floor(256·c/s)` over its offers. A lot then costs at
least its rate times its size in units of 1/256 of a price tick.
Sum the value of the selected loads and the minimum value from
each unselected group, then subtract the value of all allowances,
even unused ones. Rounding this total up to a whole tick gives a
lower bound. Exact offer prices still determine the winning orders.

Some constraints involve only purchases. Dropping them gives a
relaxation. Its optimum is conclusive only if the reconstructed
orders satisfy every original constraint and the recomputed cost
matches. The group search handles up to 4,096 rows and columns,
65,535 nonzeros and 4,096 group options. Both searches have a
visit budget of at most 200,000. Size limits, interrupted searches,
unrepresentable prices and failed checks return control to the
general solver. These searches use integer arithmetic for their
costs. They do not produce a Lean proof of search completeness.

## A coupled public network

On `qnet1` a purchase also participates in constraints across
resources. The independent offer tables alone do not close this
problem. The solver uses three changes in the general search.

1. Eliminate a private billing equation when its implied range
   respects the bill's bounds. Iterate when eliminating a total
   exposes another private bill. Reorder the resulting model by
   prices, bounds and the full sorted neighborhoods of each row
   and column. This [order](../src/pdlp/milp/reduce/order.rs)
   helps the search repeat its decisions under permutations.
   Symmetric columns can still tie.
2. On a fresh lower-bound basis, price a tight capacity row up to
   the cheapest remaining cost per unit. Skip rows touching an
   earlier pivot to keep a triangular basis. Count every exchange
   and refactor once. The LP rechecks the basis. On coupled loads
   with this start, cap the support of candidate rounding cuts at
   four times the average row width. This limits cut generation,
   leaving the original constraints in place.
3. When nearest rounding a probe fails, try dropping fractional
   unpriced uses. Check the resulting point against every row.
   For a small number of fractional variables, try split pairs
   in sequence and stop if two certified child bounds already
   close the gap. A search collecting branching history still
   completes the batch.

The [32-LP runs](results/milp/purchases/runs.tsv)
span the same 18 forms and four orders per form as the new sample
trials. In every case the old build hit the cap and the new one
returned the optimum at 29 LPs and 1,757 pivots. Total pivots fell
from 374,060 to 126,504. Process instructions fell from 107.52
to 46.86 billion and solve time from 6.119 to 2.301 seconds.
All 72 pairs used fewer pivots, instructions and seconds.

At a limit of 10,000 LPs both builds finished all 72. The new
build used 31 LPs and 1,795 pivots each. A different LP budget
can change which probes fit, so these two totals differ. No model
name, reference value, order seed or known solution is used by
the solver.

## Allocation counts

We measured allocations within each single-threaded solve using
the [heap probe](milp-coordinates.md#reproduce-the-comparison).
The first two columns of measurements are sums over pairs. The
last is the largest live allocation total in a single solve.
It excludes parsing, stack space and other process memory.
Each of the 151 tables repeated byte for byte.

| Group | Pairs | Requests | Requested bytes | Peak live bytes |
| --- | ---: | ---: | ---: | ---: |
| Generated orders | 19,344 | 5,638,005 → 1,058,067 | 2,590,027,353 → 645,359,944 | 402,002 → 168,416 |
| `qnet1` at 32 LPs | 72 | 1,893,359 → 899,264 | 3,459,372,803 → 1,513,438,954 | 4,213,340 → 2,287,072 |
| `qnet1` at 10,000 LPs | 72 | 3,004,490 → 933,176 | 4,243,463,437 → 1,534,415,794 | 4,213,340 → 2,287,072 |
| Public controls | 264 | 1,028,157 → 790,609 | 1,372,912,772 → 1,076,522,057 | 18,014,136 → 18,014,136 |

[None of the 19,752 pairs](results/milp/purchases/allocations.tsv)
increased any of the three measures. Every generated pair and all
144 dedicated network pairs reduced all three. Among the controls
51 used fewer requests and bytes, and 18 had lower peaks. All
257 controls other than `qnet1` kept identical statuses, objectives,
bounds, violations, LP counts and pivot counts. In addition to
avoiding LPs, the solver reuses basis storage and allocates cut
terms only after checking width and violation.

## Full sample

Both versions finished all **4,440 solves** within one second
each. Each run of the 24-model panel gave 17 numerical optima
and seven infeasible results. The [113 earlier trials](milp-balances.md#full-sample-and-wider-checks)
per model and 72 additional trials cover 180 distinct combinations
of form and order, plus five repeats. Four orders per form cover
all 18 forms in the additional runs. Two of those four orders,
`309773` and `491407`, were reserved for this comparison.

| Group | Pairs | Supplied checks | Audited checks | Solve seconds |
| --- | ---: | ---: | ---: | ---: |
| Earlier layouts | 2,712 | 2,599 | 2,712 | 163.944 → 142.850 |
| Additional layouts | 1,728 | 1,656 | 1,728 | 107.179 → 93.013 |
| Total | 4,440 | 4,255 | 4,440 | 271.123 → 235.863 |

The [integer proof for `ic97_potential`](milp-sample.md#why-the-scores-differ)
establishes 3,942. The supplied reference differs by more than
the existing scoring tolerance. Each score uses the same solution.
The largest residual fell from `2.49e-9` to `4.66e-10`, rounded
up. The longest new solve took 0.519 seconds, rounded up, on
[`timtab1` with transferred costs](results/milp/purchases/pilot-prices.tsv).

| Inputs | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: |
| `qnet1` | 23,916 → 5,735 | 2,001,091 → 332,075 | 614.71 → 121.39 | 34.992 → 5.621 |
| `timtab1` | 1,722,122 | 32,892,206 | 1,699.51 → 1,538.67 | 80.055 → 74.062 |
| Other 22 | 2,312 | 262,451 | 3,158.94 → 3,159.03 | 156.077 → 156.180 |
| Total | 1,748,350 → 1,730,169 | 35,155,748 → 33,486,732 | 5,473.15 → 4,819.09 | 271.123 → 235.863 |

Every sample run of `qnet1` used 31 LPs and 1,795 pivots. On the other
23 models all statuses, objectives, bounds, residuals, LPs and
pivot counts were identical. The network and timetable each
used fewer instructions and seconds in all 185 pairs. Among
the remaining 4,070 pairs, instructions increased on 2,074 and
time increased on 1,980. Their total time grew by 0.07%.

The [timetable search](../src/pdlp/milp/tension/circuit/proof/basis.rs)
still dominates the pivot count. A pivot changes the inverse
basis by a rank-one update. The solver holds the first update
on the stack and applies it to rows needed for pricing. Once
the second pivot is known, it writes both updates to each affected
row in the original arithmetic order. A lone update is applied
before reusing the basis. This reduces row traffic without changing
the branch decisions. Median time on `timtab1` fell from 433
to 401 ms. Reducing the number of pivots remains open.

## Wider controls

| 72-model panel | Supplied checks | Audited checks | Timeouts | Stronger / weaker bounds on common timeouts |
| --- | ---: | ---: | ---: | ---: |
| Original, five rounds | 280 | 300 | 60 | 11 / 11 |
| Mixed shifts | 56 | 60 | 12 | 2 / 3 |
| Mixed signed copies | 55 | 59 | 13 | 2 / 3 |
| Transferred costs | 51 | 54 | 18 | 4 / 4 |
| Transfers with other changes | 48 | 51 | 21 | 4 / 2 |

Both builds passed the same checks in every row. Each of the
five original rounds had 56 supplied and 60 audited passes.
Among the 60 original timeouts the weaker bounds occurred on
`gen-ip002` four times, `gen-ip054` three times and `mas74`
and `mas76` twice each. Incumbents were unchanged. With
[transferred costs](results/milp/purchases/wide-prices.tsv)
the solver improved incumbents on `markshare_4_0` and
`neos-4954672-berkel`. A one-second deadline allows different
amounts of search. Bound and incumbent comparisons use a tolerance
of `1e-8`, absolute or relative.

With a [64-LP limit](results/milp/purchases/fixed.tsv) on the
original inputs, supplied passes rose from 51 to 52, audited
from 55 to 56. With the [order reversed and a 32-LP limit](results/milp/purchases/reverse.tsv)
the changes were 50 to 51 and 54 to 55. In both comparisons
`qnet1` accounted for the gain. No bound or incumbent worsened.
The only other change in work counts was on `neos-1396125` at
64 LPs, from 22,106 to 22,102 pivots.

## Reproduce the comparison

The [run list](results/milp/purchases/runs.tsv) gives each
manifest, order, seed and budget. The [binary hashes](results/milp/purchases/binaries.sha256)
identify the release builds at `705cf6b2` and `e884c7b7`.
The CLI trials ran on December 31, 2026 on an Apple M5 Pro
with `direct`, one CPU thread, one second per solve and tolerance
`1e-8`. The two builds alternated first position. Solve times
exclude parsing and export. Instructions cover the process.
Other local jobs ran alongside some trials. These results measure
CPU work and give no evidence about GPU throughput.

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and set `runs=benchmarks/results/milp/purchases/runs.tsv` in
the [replay loop](milp-windings.md#reproduce-the-comparison).
The following tests check the independent references, replay
the saved comparisons and verify the allocation counts.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_milp_forms \
  test_report_milp_forms.SavedComparisons.test_saved_purchases \
  test_report_milp_heap.HeapRecord.test_saved_purchases_heap
mise run bench-test
```
