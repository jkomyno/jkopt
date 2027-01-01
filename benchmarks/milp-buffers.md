# Reusing memory during MILP search

Each of the 24 sample models passed the [audited check](milp-sample.md#why-the-scores-differ)
60 times. The independent integer proof for `ic97_potential` gives
3,942. The frozen score still accepts **23/24** per pass. The
[public checks](results/milp/buffers/passes.tsv) retain both counts.

## What changed

* The [brancher](../src/pdlp/milp/branching.rs) stores both
  direction counts together. It keeps a reusable list of scores
  for fractional candidates. If only one candidate qualifies it
  can choose it immediately. Pseudocosts, ties and the order in
  which the solver probes children still matter.
* [Point checks](../src/pdlp/milp.rs) read projected values only
  when a row needs them. A small signed penalty system can go
  straight to the [vertex calculation](../src/pdlp/milp/penalties/vertices.rs)
  in its original coordinates. The solver still checks the returned
  point against the input.
* [Simplex](../src/pdlp/simplex.rs) counts the basic columns in a
  packed snapshot before overwriting its live state. It then
  restores the snapshot directly. In the [sparse factorization](../src/pdlp/simplex/factor.rs),
  the number of entries retained during elimination sizes the
  transposed factors. Columns can reuse buffers from earlier
  factorizations by size. Transpose cursors double as the starting
  positions for unit solves.
* Individual pivot rows and lengths fit in the matrix index type.
  Offsets across all pivots keep the full machine word. The
  forward solve loads four sparse entries together while keeping
  every subtraction in order, even if a row occurs twice.

## Public MILPs

The [run list](results/milp/buffers/runs.tsv) compares `a9f0280c`
with `a07c22c2` before the loop change and `2c989a31` after it.
Each stage has three rounds each of the original, reversed and
shuffled orders, plus one pass in each of 21 forms. The stages
use different shuffles. There are 44 different pairs of form
and order across the two. The forms include altered signs, origins,
objective coefficients, extra variables and combinations of changes.

All 1,440 paired trials matched on status, objective, bound,
residual, LP count and pivot count. Each pass contains 17 optima
and seven infeasible models. The slowest final solve was 362.44 ms.
There is no clear sample speed change.

| Stage, 720 pairs each | LPs each build | Pivots each build | Instructions before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: |
| Initial | 252,432 | 5,387,388 | 624.93 → 624.85 billion | 30.458 → 30.402 |
| Final | 251,853 | 5,263,442 | 615.33 → 615.44 billion | 30.009 → 29.958 |

In the final stage 318 individual runs used more instructions
and 368 took longer. `timtab1` accounted for 5,169,942 pivots.
The totals differ between stages because the shuffles change
the sequence of relaxations.

Every original [compact round](results/milp/buffers/final-compact.tsv)
retained 59/72 supplied and 63/72 audited. Both builds timed out on
the same nine models. In the five initial rounds, 15 unfinished
bounds strengthened, ten weakened and 20 tied. In the three final
rounds, 14 strengthened, one weakened and 12 tied. The comparison
uses an absolute tolerance of `1e-8`. All unfinished incumbent costs
agreed.

At [64 LPs](results/milp/buffers/final-short.tsv) the final builds
passed 174/216 audited checks, with 42 searches still open. All
[three orders of `neos17`](results/milp/buffers/final-closed.tsv)
closed at 4,096 LPs per solve. The 219 pairs had identical answers,
bounds, residuals, LPs and pivots. Total instructions fell 0.62%
and 90 individual pairs used more.

## Allocation measurements

Each public pair ran twice without a deadline. The [saved
comparisons](results/milp/buffers/allocations.tsv) count allocations
and reallocations. Total bytes include repeated requests over the
life of the search. The peak measures live allocations during a
single solve. These groups overlap on some inputs.

| LP cap and panel | Pairs | Allocation requests before → after | Total bytes before → after | Largest peak in bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| [10,000, sample](results/milp/buffers/heap-sample.tsv) | 72 | 67,137 → 63,686 | 128,927,633 → 127,643,181 | 3,539,368 → 3,539,368 |
| [64, sample](results/milp/buffers/heap-budget.tsv) | 72 | 65,694 → 62,252 | 122,461,598 → 121,196,922 | 1,764,536 → 1,764,536 |
| [64, compact](results/milp/buffers/heap-short.tsv) | 216 | 620,535 → 489,119 | 914,380,589 → 868,074,126 | 7,976,350 → 7,673,198 |
| [4,096, `neos17`](results/milp/buffers/heap-closed.tsv) | 3 | 569,012 → 207,756 | 483,306,497 → 208,824,285 | 2,392,612 → 2,202,731 |
| Longer searches | 10 | 3,516,646 → 2,290,332 | 1,098,828,480 → 965,981,053 | 17,468,792 → 17,467,288 |

The longer checks take each unfinished model to the largest
LP count either build reached in the final timed comparison.
The extra [`mas76` check](results/milp/buffers/heap-late-mas76-weaker.tsv)
uses the 48,099 LPs reached in the one run with a weaker bound.
The baseline completed 48,202 LPs in that second. At the equal cap,
the solutions, bounds and 260,261 pivots match.

All 373 pairs agreed on status, objective, bound, violation, LPs
and pivots. There were 55 unfinished searches. Allocation requests
fell 35.67% and total requested bytes fell 16.60%. No individual
comparison used more requests, bytes or peak live memory. Requests
fell on 97 pairs, requested bytes fell on 106 and peak live
bytes fell on 91. The remaining measurements tied.

## Independent penalty models

Both builds agreed with one-thread HiGHS 1.16.1 in all **6,000**
trials on 2,000 new [random models](milp-penalties.md#new-random-models).
The largest checked residual was below `2.27e-13`. Each model
appears in original, reversed and shuffled order. In the
[scattered suite](results/milp/buffers/irregular/scattered.tsv)
three models used LPs in all three orders. They accounted for
all 104 LPs and 663 pivots on each build.

| 3,000 pairs each | Without an LP | Solver time before → after | Process instructions before → after |
| --- | ---: | ---: | ---: |
| [Signed](results/milp/buffers/irregular/signed.tsv) | 3,000 | 75.64 → 58.84 ms | 59.02 → 58.94 billion |
| Scattered | 2,991 | 88.85 → 94.53 ms | 59.38 → 59.49 billion |

These are short solves. Total time in the solver fell 6.76% but
3,768 individual solves took longer, including 2,686 scattered
cases. With process startup and I/O, total wall time rose from
24.19 to 24.22 seconds.

The [signed](results/milp/buffers/irregular/heap-signed.tsv)
and [scattered](results/milp/buffers/irregular/heap-scattered.tsv)
probes recorded 27,928 → 16,331 allocation requests and
4,637,918 → 3,549,372 total bytes. The largest peak fell from
97,984 to 94,112 bytes. All 5,991 solves that skipped the LP
used just one allocation for the result.

## LP and QP checks

The [initial simplex comparison](results/milp/buffers/controls/initial-simplex.tsv)
exposed a slowdown. Before grouping the loads, total solve time
rose 2.42% and all four rounds were slower. The [initial automatic
comparison](results/milp/buffers/controls/initial-auto.tsv) was 1.21%
faster. Each stage has its own alternating reference runs.

| Final comparison | Rounds | Within reference tolerance per round | Total seconds before → after | Process instructions before → after |
| --- | ---: | ---: | ---: | ---: |
| [Explicit simplex](results/milp/buffers/controls/final-simplex.tsv) | 4 | 91/91 | 40.555 → 39.885 | 814.66 → 795.13 billion |
| [Automatic LP](results/milp/buffers/controls/final-auto.tsv) | 4 | 91/91 | 10.785 → 10.604 | 273.83 → 274.18 billion |
| [Maros–Mészáros QP](results/milp/buffers/controls/maros.tsv) | 2 | 132/138 | 3.011 → 3.026 | Unmeasured |

The builds agreed on status, objective and residuals in every pair.
All 138 QPs passed the solution checks. The same six reference
objectives differed at `1e-6`. The LP iteration counts matched.
Explicit simplex used 2.40% fewer instructions and 1.86% fewer
cycles. The four time reductions ranged from 0.18% to 2.85%.
Median times rose on 31 models and median instruction counts
rose on 67. Across four runs `pilot87` saved 533 ms and
`dfl001` added 251 ms. Automatic selection used 0.13% more
instructions and 1.90% fewer cycles.

In the [baseline](results/milp/buffers/controls/heap-before.tsv)
and [new](results/milp/buffers/controls/heap-after.tsv)
explicit simplex probes, 83 cases used fewer allocation requests
and eight tied. All 91 requested fewer bytes and had a lower peak.

| Explicit simplex | Before | After |
| --- | ---: | ---: |
| Allocation requests | 1,447,219 | 1,241,278 |
| Total requested bytes | 1,487,530,887 | 1,273,074,519 |
| Largest single-solve peak in bytes | 27,261,215 | 26,992,191 |

## Reproduction

The January 1–2 runs used release builds with `direct` on one
Apple M5 Pro CPU thread, without a GPU. The MILP limits were
one second per solve and tolerance `1e-8`. The short runs
also limited the number of LPs. The programs alternated run order.
Instructions and cycles include the process startup and I/O.
Solve time excludes parsing and printing. Allocation probes count
Rust requests during a solve, including the result, with no deadline.
Each saved heap table was reproduced byte for byte.

Use the [build and run instructions](milp-windings.md#reproduce-the-comparison)
with the [public manifest](results/milp/buffers/runs.tsv),
[executable hashes](results/milp/buffers/binaries.sha256) and
[allocation changes](results/milp/buffers/allocations.tsv).
The [continuous controls](results/milp/buffers/controls/binaries.sha256)
use the [LP and QP commands](milp-throughput.md#reproduce-the-follow-up)
with the revisions above. On macOS `/usr/bin/time -l` supplies
the counters. In the [independent trials](results/milp/buffers/irregular/runs.tsv)
build 0 is the candidate and build 1 is the baseline. To repeat
the scattered comparison, use the following commands.

```sh
mise exec -- uv run scripts/check_penalty_shapes.py \
  "$BIN/2c989a31/jkopt" "$BIN/a9f0280c/jkopt" \
  --suite scattered --seed 4881255 --count 1000 \
  --orders original reverse 591403 --nodes 20000 > "$OUT/scattered.tsv"
mise exec -- uv run scripts/measure_penalty_heap.py \
  "$BIN/2c989a31/jkopt-heap" --baseline "$BIN/a9f0280c/jkopt-heap" \
  --trials "$OUT/scattered.tsv" > "$OUT/heap-scattered.tsv"
mise run bench-test
```
