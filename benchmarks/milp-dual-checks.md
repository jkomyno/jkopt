# Checking timetable branches before solving the LP

On the public `timtab1` model, jkopt spent **9.53% less solve time**
across 225 paired trials. All 225 finished with identical objectives,
bounds and residuals. Every trial used fewer LPs, pivots, instructions
and cycles. On 42 new networks and fare changes, the solver finished
120 of 126 one-second trials, up from 114. Each input ran three times.

## How a split can avoid two LPs

The [timetable search](../src/pdlp/milp/tension/circuit/proof/search.rs)
branches when a circuit length lies between admissible multiples of
the period. Both branches use the same coefficients with opposite
signs. The solver computes one direction in the parent basis. For
each sign, it estimates the price needed on the new inequality to
reach the incumbent.

A quick ratio test rejects unpromising prices. To close a branch the
[basis](../src/pdlp/milp/tension/circuit/proof/basis.rs) rounds the
multipliers, combines the original inequalities using integer arithmetic
and charges any unmatched coefficient at its worst allowed endpoint.
When one child closes, the search needs no rollback for its sibling.
It still records the two observed gains in the original order.

The solver also [scans both ends of a link](../src/pdlp/milp/tension/circuit/proof/closure.rs)
together. It combines up to three inverse updates in a single pass,
reconstructing the rows needed between updates in pivot order. It
charges every pivot. The [projection](../src/pdlp/milp/tension/circuit/proof/project.rs)
uses the existing limits on links and pairs to bound its scratch space.

## Public trials

We used the [same forms and orders](milp-branches.md#full-sample)
for `timtab1` alone. These trials cover 18 forms and 220 distinct
layouts, including signed copies and moving costs along equalities.
The original model went from 9,325 to 8,334 LPs and from 169,133
to 168,142 pivots. The [two builds](results/milp/dualcheck/binaries.sha256)
both passed all [225 checks](results/milp/dualcheck/passes.tsv).

| Total for all trials | Earlier | Current | Change |
| --- | ---: | ---: | ---: |
| LPs | 2,094,576 | 1,883,977 | −10.05% |
| Pivots | 39,948,908 | 39,738,309 | −0.53% |
| Billion instructions | 1,882.26 | 1,780.89 | −5.39% |
| Billion cycles | 382.84 | 346.32 | −9.54% |
| Solve seconds | 87.97 | 79.58 | −9.53% |

The [heap comparison](results/milp/dualcheck/allocations.tsv)
covers `timtab1` and `timtab1CUTS` at 1, 6,400 or 10,000 LPs with
no clock limit. All 34 pairs repeated byte for byte. Requests fell
from 4,857 to 4,457 and requested bytes from 236,760,329 to
211,573,641. Each pair used fewer bytes. Peak live bytes fell on
21 pairs and held on 13, with a maximum of 4,137,756 in both builds.
On the original input at 10,000 LPs the solver used 102 requests
and 7,109,615 bytes, down from 117 and 8,122,207.

## Fresh networks and fares

After freezing the solver we drew seeds for 30 new networks and 12
fare variations. Each run has a one-second limit on one CPU thread.
We also ran two rounds each with an LP cap or a pivot cap. Each
[exported point](../scripts/check_timetables.py) must pass the
original rows. A pass also requires a closed gap in budget. The
larger generated cases have no independent optimum here.

| Additional limit | Pairs | Passes | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [None](results/milp/dualcheck/seconds-networks.tsv) | 126 | 114 → 120 | 1,251,870 → 1,137,779 | 21,965,400 → 22,447,364 | 955.21 → 929.25 | 45.27 → 41.51 |
| [12,000 LPs](results/milp/dualcheck/nodes-fares.tsv) | 84 | 54 → 62 | 584,824 → 552,024 | 10,293,112 → 10,912,494 | 475.54 → 474.34 | 22.31 → 21.13 |
| [120,000 pivots](results/milp/dualcheck/pivots-networks.tsv) | 84 | 38 → 38 | 380,750 → 337,202 | 6,495,620 → 6,486,516 | 336.79 → 317.83 | 15.77 → 14.23 |

At one second, one network and one fare variation finished in all
three rounds after timing out before. Two networks still timed out
in every round. A fixed LP count let the solver search further,
raising total pivots 6.02%. At a fixed pivot cap all 84 pairs
used fewer LPs, instructions and seconds. Forty-six hit that cap,
including every [changed fare](results/milp/dualcheck/pivots-fares.tsv).
The two stronger bounds came from the same network in both rounds.

We also replayed the 318 [earlier controls](milp-pivots.md#new-networks-and-fares)
and added 96 [fresh phase grids](results/milp/dualcheck/fresh-grid.tsv).
Across all 708 pairs the solver passed 598 checks, up from 582.
Every trial returned a verified point. No pass was lost, no bound
weakened and no objective worsened by more than `1e-8`. All 288
small optima matched exhaustive enumeration. On the 582 pairs
both builds finished, total pivots fell 0.66%. One grid,
`mini870654`, needed 111 instead of 110.

## Reproduce the comparison

We ran these tests on an Apple M5 Pro on January 1, 2027, in
binary64 with one CPU thread per solve and tolerance `1e-8`.
Some other local work overlapped. Timings and cycles vary with load.
The hardware counters cover the CLI process. The Rust allocation
probe measures the solve alone.

Build `7fe4c338` and `9065e295` using the
[build instructions](milp-coordinates.md#reproduce-the-comparison).
Use the [recorded options](results/milp/dualcheck/runs.tsv) in the
[replay loop](milp-windings.md#reproduce-the-comparison), setting
`runs=benchmarks/results/milp/dualcheck/runs.tsv` and using the
current scripts. Repeat the six heap tables for comparison.
`mise run bench-test` rebuilds the small references and checks
the [saved comparisons](../scripts/test_report_windings.py).
