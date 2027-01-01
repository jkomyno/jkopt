# Less work per timetable pivot

Both builds solved all **246 public trials** of `timtab1` with a
one-second limit. They used the same number of LPs and took the
same number of pivots in every pair. The new build executed fewer CPU
instructions in all 246 pairs. Solve time fell 0.68% in total, though
21 trials took longer.

## What changed

The [cut scan](../src/pdlp/milp/tension/circuit/proof/closure.rs)
skips inequalities already tight in the current basis. When selecting
a new batch, it computes each violation once and reuses the space for
the row weight until the solver needs that weight again. The
[basis](../src/pdlp/milp/tension/circuit/proof/basis.rs) initializes
each direction from its first term and scales it while updating prices.

Before descending into one child, the search saves the state needed
to return to its sibling. The saved columns now occupy 21 bytes each,
and the log stores only the active width. Inverse rows still need
a backup only on their first write after a fork.

## Public model

We compared `10418b73` and `985d8b18` on 21 forms of the same model,
including changes of clock origin. The [22 tables](results/milp/durations/passes.tsv)
cover 241 distinct form and order combinations plus five repeats.
Objectives, lower bounds and residuals agreed throughout.

| Total over 246 pairs | Before | After | Pairs with an increase |
| --- | ---: | ---: | ---: |
| LPs | 2,059,670 | 2,059,670 | 0 |
| Pivots | 43,415,934 | 43,415,934 | 0 |
| Instructions | 1,913,550,014,972 | 1,876,700,322,326 | 0 |
| Cycles | 370,379,237,206 | 367,753,304,467 | 13 |
| Solve seconds | 85.131 | 84.556 | 21 |

## Memory at a fork

We ran [52 paired heap checks](results/milp/durations/allocations.tsv)
on `timtab1` and `timtab1CUTS`. Both builds finished 34 solves and
hit the LP limit in the other 18. All points had the same objective
and violation. The bounds, LP counts and pivots matched. Repeating
all nine tables produced byte-for-byte identical results.

| Bytes or requests | Before | After | Pairs with a decrease |
| --- | ---: | ---: | ---: |
| Allocation requests | 6,051 | 6,051 | 0 |
| Requested bytes | 289,911,985 | 277,505,785 | 40 |
| Sum of per-solve high-water marks | 169,293,120 | 160,823,360 | 40 |
| Largest single high-water mark | 4,137,756 | 3,969,756 | |

No pair increased any of these measures. On the [original input](results/milp/durations/heap-duration.tsv),
peak live bytes fell from 3,793,896 to 3,539,368 at 94 requests,
8,334 LPs and 168,142 pivots in each solve.

## Network and fare changes

All 888 pairs agreed on status, incumbent objective and residual.
Both builds passed all 384 trials with exhaustively enumerated optima.
For larger generated networks and changed fares, a pass checks a
feasible point and a closed solver gap. We have no independent
optimum for those inputs.

| Inputs and limits | Passes in each build |
| --- | ---: |
| Earlier small networks, grids, generated networks and fares, including LP limits | 282/318 |
| Second grid | 96/96 |
| [42 networks and fare changes](milp-dual-checks.md#fresh-networks-and-fares), one second | 120/126 |
| Same inputs, 120,000 pivots | 38/84 |
| Same inputs, 12,000 LPs | 62/84 |
| New grid, networks and fares | 170/180 |
| **Total** | **768/888** |

Each build stopped at 46 LP limits, 46 pivot limits and 28 deadlines.
All 24 changed-fare trials at 120,000 pivots still missed the cutoff.
The 860 pairs that avoided a timeout used 3,019,430 LPs and
58,958,631 pivots in each build, with identical bounds. Instructions
fell 1.62% in total but rose in 178 pairs. Including timeouts,
instructions fell 1.47% and solve time fell from 139.04 to 138.48
seconds. There were 179 increases in instructions and 387 in solve time.

Two one-second runs had different lower bounds. We [replayed each
stopping point](results/milp/durations/replay.tsv) in both builds.
The bounds, incumbent objectives, residuals and LP counts matched at
all four pivot limits.

| Network | Pivots before → after | Bound before → after | Incumbent |
| --- | ---: | ---: | ---: |
| `fresh284161` | 485,759 → 481,901 | 595,312 → 588,834 | 645,807 |
| `fresh19536323` | 696,574 → 699,230 | 620,251 → 632,052 | 671,845 |

## Reproduce the comparison

We ran on an Apple M5 Pro on January 1, 2027, in binary64 with one
CPU thread per solve and tolerance `1e-8`. Some local work overlapped.
The macOS counters cover the whole CLI process. The Rust heap probe
measures the solve alone. Small timing differences depend on load.

[Build both revisions](milp-coordinates.md#reproduce-the-comparison)
and follow the [replay loop](milp-windings.md#reproduce-the-comparison)
with the current scripts and `runs=benchmarks/results/milp/durations/runs.tsv`.
Repeat the nine heap tables in another output directory and compare
them with `cmp`. For the four fixed pivot limits, obtain the MPS text
from `check_timetables.models("generated", seed)` by matching the name
above, with seeds `284141` and `19536298` respectively. Run each
binary at both limits for that network.

```sh
/usr/bin/time -l "$binary" solve "$model" --method milp --threads 1 \
  --tolerance 1e-8 --time-limit 5 --node-limit 1000000000 \
  --iteration-limit "$limit" --search-stats --solution "$point"
```

Check each point with `check_milp.verify(model, point, objective, exact=True)`
using `Path` arguments and the incumbent in the table. The
[archive tests](../scripts/test_report_windings.py) in `mise run bench-test`
recompute the small optima and match each fixed pivot replay to its
one-second result.

## Stronger bounds before a pivot

A follow-up compared `985d8b18` with `d861737f`. At a fixed LP
or pivot limit, **251 of 252 unfinished trials** had a stronger
lower bound and one tied. The two builds solved the same inputs.
The [basis](../src/pdlp/milp/tension/circuit/proof/basis.rs)
estimates where the new branch would move the relaxation and looks
for another row violated there. It prices that row alongside the
branch, then checks the combination with integer arithmetic. Only
this check can raise the bound. The estimate needs no new LP or pivot.

The solver also keeps a bit set of nonbasic cuts for root pricing,
pairs each ratio test with its reduced price and compares eight
path lengths at a time when building the initial cuts.

### Fixed limits and deadlines

We repeated the 888 generated trials above and added 84 fresh inputs
at 64, 4,096 and 12,000 LPs each. The same 860 of 1,140 trials passed,
including all 384 with independently enumerated optima. Every pair
agreed on status, incumbent objective and residual. For other cases
the comparison checks feasibility and the gap reported by the solver.

| Stopping point | Pairs | Stronger lower bound | Same | Weaker |
| --- | ---: | ---: | ---: | ---: |
| Closed gap | 860 | 0 | 860 | 0 |
| LP limit | 206 | 205 | 1 | 0 |
| Pivot limit | 46 | 46 | 0 | 0 |
| One second | 28 | 27 | 0 | 1 |

The single weaker deadline result was on `fresh19536323`. At
699,903 pivots the old build reported 641,114. The new build reached
698,534 pivots in one second and reported 622,690. At the two fixed
limits the new bounds were 641,956 and 622,690, versus 641,114 and
620,251. On [all 56 paired replays](results/milp/crossings/replay.tsv),
the new bound was stronger. These replays allow ten seconds so each
solver reaches the specified pivot limit. They are separate from
the one-second scores.

Over all 1,140 pairs, instructions fell 0.60%, from 3.838 to 3.815
trillion. Total solve time rose 0.32%, from 174.984 to 175.550 seconds.
The time-limited runs accounted for the increase in pivots. On the other
1,112 comparisons, the new solver used 217 fewer LPs and 1,145 fewer
pivots with no increases.

### Public timings and allocations

All 246 trials on `timtab1` solved in both builds. Every pair used
fewer instructions. In 98 trials the solver saved one LP and two pivots.
The other 148 pairs tied on both counts. Solve time increased in 69 trials.

| Total over 246 pairs | Before | After |
| --- | ---: | ---: |
| LPs | 2,059,670 | 2,059,572 |
| Pivots | 43,415,934 | 43,415,738 |
| CPU instructions | 1,876,636,128,127 | 1,858,697,510,544 |
| Cycles | 366,832,290,697 | 366,188,762,305 |
| Solve seconds | 84.023 | 83.911 |

Across [52 repeated heap checks](results/milp/crossings/allocations.tsv),
34 pairs solved and 18 reached the LP limit. Six unfinished bounds
improved. Every pair used fewer allocation requests and bytes.
Total requests fell from 6,051 to 5,916 and requested bytes from
277,505,785 to 275,060,265. Peak live bytes fell in 12 pairs and
tied in 40. The largest peak stayed at 3,969,756 bytes.

Use the [same build and replay commands](#reproduce-the-comparison)
with the [new manifest](results/milp/crossings/runs.tsv). For each
entry in `replay.tsv`, get the suite and seed from the named table,
select the model by name from `check_timetables.models(suite, seed)`,
and run both binaries with `--time-limit 10` and the given pivot
limit. The [archive tests](../scripts/test_report_windings.py) check
the correspondence between each deadline and both replays.
