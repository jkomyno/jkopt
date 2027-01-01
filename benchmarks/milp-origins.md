# Moving clocks and pricing binary choices

jkopt passed the audited checks on **11,304 of 11,304** sample MILPs,
up from 10,236. We used 471 trials per model, with 466 distinct
combinations of formulation and order. The original references
accepted **10,833**, up from 9,831. Every trial kept all 24 models.
They share the same 24 underlying problems, so the results measure
robustness to reformulation. The [wider controls](#wider-controls)
and new generated models test other structures.

## Results on public models

The [form generator](../scripts/mps_forms.py) changed the origins of
individual variables. Each variable eligible for a shift had integral
finite bounds or an integral lower bound and no upper bound. The
generator checked that each constant could be written exactly and
compared the projected model with the original using rational arithmetic.
The [runner](../scripts/check_milp_forms.py) checked each returned point
on both models. It counted only results meeting the time, status, gap,
residual and objective checks.

- `origins` moves some general integers and continuous coordinates.
- `positive-origins` uses only positive shifts. It tests whether the
  solver can distinguish an offset from an actual release date.
- `mixed-origins` also moves and reverses binary variables. It varies
  row signs, scales and multiplicities, splits equalities, introduces
  some slacks and puts the objective in an equation.

Each form used eight development orders and eight orders chosen
after the first implementation. A trial is one model, form and order.
Each row below covers the same 24 models.

| New form | Audited passes before → after | LP solves before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: |
| [Origins](results/milp/origins/oos-origins.tsv) | 128 → 384 | 3,748,259 → 134,397 | 270.74 → 18.79 |
| [Positive origins](results/milp/origins/oos-positive-origins.tsv) | 129 → 384 | 3,769,561 → 134,397 | 271.79 → 18.74 |
| [Mixed changes](results/milp/origins/oos-mixed-origins.tsv) | 120 → 384 | 2,562,589 → 134,494 | 271.42 → 19.01 |
| Total | 377 → 1,152 | 10,080,409 → 403,288 | 813.95 → 56.55 |

The links point to the second halves. The `origin-` tables contain
the development halves. On the other 576 trials, audited passes
rose from 187 to 576. Solver time fell from 408.89 to 28.24 seconds.
The largest checked residual on the new forms was below `8.74e-11`.

Across all 1,152 pairs, the supplied checks accepted 377 results
before and 1,104 after. The [independent proof for
`ic97_potential`](milp-sample.md#why-the-scores-differ) gives 3,942.
The difference from the supplied reference exceeds the unchanged
scoring tolerance. We keep both columns in every table.

Pivots fell from 85,126,313 to 8,494,435 and process instructions
fell 92.66%. In 211 pairs the candidate took longer. It used more
instructions in 195 and more pivots in 62. On `timtab1` it used
8,343,153 pivots against 5,136,188. It finished all 48 trials
in 16.33 seconds in total. The baseline timed out in each trial.

The [earlier 7,128 trials](milp-optional-paths.md#results-on-public-models)
retained every decision, objective, bound, LP and pivot count. A final
six orders per form across all 21 forms added 3,024 trials. Audited
passes rose from 2,731 to 3,024 there. All 8,007 optimal results and
3,297 infeasibility decisions across the full sample passed their
respective audited checks. The longest solve took 0.531 seconds
or less. The largest checked residual was below `4.66e-10`.

| Sample total | Before | After | Change | Pairs with increases |
| --- | ---: | ---: | ---: | ---: |
| LP solves | 17,042,671 | 3,959,826 | −76.77% | 66 |
| Pivots | 187,018,643 | 83,913,894 | −55.13% | 83 |
| Process instructions, trillions | 32.475 | 11.930 | −63.27% | 4,778 |
| Cycles, trillions | 7.258 | 2.696 | −62.86% | 5,267 |
| Solve seconds | 1,624.59 | 581.79 | −64.19% | 6,032 |

The [development misses](results/milp/origins/misses.tsv) include four
regressions on `neos-2656603-coxs` at `758e673b`. A partial translation
had discarded a switch reversal. At `11a28798` there were 15 remaining
misses on the sample layouts tested then. Fourteen were on
`neos-480878`, where cancellation in prices affected the choice of
coordinates. One was on `neos-2626858-aoos`, where we needed to keep
opening credits when translating sales. All 19 passed in the final
run. These examples informed development. The second group of eight
orders was initially reserved, then used to diagnose failures.

## How the solver recovers the coordinates

[Recentring](../src/pdlp/milp/reduce/origins.rs) shares the matrix
and linear costs. It checks each new row side and price constant
for exact representation. It skips a continuous shift if the distance
to zero could erase a change larger than the requested tolerance.
An incumbent hint must survive the round trip. A failed translation
can retry with just one group of variables. Native schedules can run
before a second attempt with translated release times.

Some clocks have a stronger test. With `n` jobs, processing times
`p[i]` and independent offsets `a[i]`, the lag from job `i` to
job `j` must satisfy

```text
w[i,j] = p[i] + a[j] − a[i]
out[i] + in[i] = (n − 2) p[i] + sum(p)
(n − 1) p[i] − out[i] = n a[i] − sum(a)
```

The [schedule solver](../src/pdlp/milp/schedule.rs) can recover
the processing times for `n > 2` and choose a common origin.
Two jobs determine only the sum of their processing times.
Matching all row and column sums still leaves room for an inconsistent
lag. The fitted matrix is a sum of row and column effects, so its
inner product with the residual vanishes. The difference of squared
norms must equal the sum of squared residuals. Testing that this
integer is zero needs just one extra scalar.

## Eliminating a binary choice

The [binary pricing code](../src/pdlp/milp/parity/price.rs)
combines copies and signed copies, then charges each affine parity
output once. It separates independent components and works in a
basis of priced outputs. Even when many choices share a block,
eliminating one of them can be cheap.

Pick a free bit and let `h` be one chargeable bit that changes with
it. Every other affected bit is `h` XOR a difference independent
of the free bit. If these differences have rank at most four, the
[local table](../src/pdlp/milp/parity/price/thin.rs) needs at most
16 entries. For each assignment to the differences, let `D` be
the cost at `h = 1` minus the cost at `h = 0`. Their sum is the
total signed weight `T`, so the cheaper choice costs
`(T − |D|) / 2`. Save the choice in a 16-bit mask for reconstruction.

A Walsh transform computes every `D` at once. Transforming the
absolute values gives the new weights on the remaining differences.
Scaling the original integer charges by eight keeps the divisions
exact. Each conditional cost stays a multiple of eight, so replacing
`D` by `|D|` changes entries by multiples of 16. Applying the same
transform twice multiplies the input by the table length, which
divides 16. A dense interaction can exceed the local rank or work
limit. It then needs a different pricing method or the general solver.

We used seven forms of each of three [generated families](../scripts/check_milp_forms.py).
The rows include paths, overlapping strips and more general binary
costs. Across 2,016 one-LP trials, passes rose from 671 to 2,016.
The baseline used 491,984 pivots. The new build used zero.
Instructions fell 55.92% and total solve time fell from 6.21 to
0.78 seconds. All 2,016 solves finished faster.

## One LP per solve

Under this cap, zero LPs means the solver made its decision before
calling an LP solver. Enumeration, arithmetic, input checks and
the reconstruction of the point still cost time.

| Public stress test | Audited before → after | Pivots before → after |
| --- | ---: | ---: |
| `nsa` | 50 → 96 of 96 | 94,034 → 0 |
| `glass4` | 71 → 96 of 96 | 28,105 → 0 |
| `berlin_5_8_0` | 96 → 96 of 96 | 0 → 0 |
| `neos-3046615-murg` | 0 → 24 of 24 | 79,710 → 0 |
| `graphdraw-domain` | 0 → 24 of 24 | 5,904 → 0 |
| `fhnw-binpack4-4` | 0 → 24 of 24 | 76,660 → 0 |

The first three rows use 18 earlier forms with four seeds and the
three new forms with eight seeds. The others use just the new forms.
The expanded [glass4 trial](results/milp/origins/probe-expanded.tsv)
that still failed in development now passes. On `graphdraw-domain` total time
rose from 0.043 to 2.526 seconds.
The baseline stopped at its LP limit each time. Across all six rows
solve time fell 25.23% and instructions fell 39.51%.

All 64 [timetable trials](results/milp/origins/phase-mixed-origins.tsv)
under this cap reached the LP limit. Checked incumbents rose from
50 to 64 and pivots fell from 115,373 to 24,199. On the shifted
`timtab1` and `timtab1CUTS` inputs the old lower bounds were about
28,694 and 613,590 respectively. All new lower bounds were between
617,685 and 617,783. The schedule search checks omitted inequalities
when restoring the schedule.

The [walk search](../src/pdlp/milp/tension/circuit/proof/closure.rs)
uses the range of each link and the cost of waiting to estimate
where a longer walk could give a useful cut. It reconstructs a
walk before accepting the inequality. The estimated waits enter
only the choice of walks. The search starts earlier when there
are few LPs for the number of independent circuits. The allocation
for cuts also depends on the number of LPs left.

On 126 generated networks we limited both builds to the same
number of LPs. Each cell below counts stronger checked lower bounds
on the same inputs. None weakened at a matched limit. None of
these short runs proved optimality.

| LPs | 1 | 4 | 8 | 9 | 12 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Stronger bounds | 126 | 126 | 126 | 81 | 36 | 36 | 0 |

All 126 bounds also improved at one LP with 32 pivots, and again
with 128. Both builds solved the 96 small grid controls. Across
the 1,230 comparisons every incumbent kept its objective. Pivots
rose from 1,397,958 to 1,494,904, including a rise from 3,671 to
39,285 at one LP without a pivot cap. Instructions fell 6.36% and
solve time fell from 39.67 to 37.38 seconds. Increasing a budget
can change the starting cuts. On `timtab1` a separate diagnostic
gave a bound near 677,375 at 16 LPs but 634,030 at 18.

In 24 price tests on `sp98ir` the solver returned 24 checked points,
up from 20. A [unit move](../src/pdlp/milp/reduce/singletons/neighbor.rs)
can rescue a rejected total when its floating-point spacing is coarse.
This can change the incumbent price. The move checks every original row
and preserves the limit status and bound. None of these points proved
optimal. On `ran14x18-disj-8`, both builds passed 15 of 24 checks.

In 384 more layouts of `neos-2656603-coxs`, infeasibility decisions
rose from 192 to 384. A separate set of 884 development and
343 reserved inventory layouts covered that model and
`neos-2626858-aoos`. The previous build reached its limit on all
1,227. The new build detected infeasibility without an LP on each.

The [cover search](../src/pdlp/milp/cardinality/cover.rs) counts
the disjoint groups a solution has to hit, then tests whether a cover
with one fewer choice is possible. Projection carries information
from earlier sweeps to the next one. On 95 difficult grouped and
overlapping covers, 41 completions rose to 73. Both builds reached
the LP limit in the remaining 22.

## Wider controls

| Compact panel | Supplied checks before → after | Audited checks before → after |
| --- | ---: | ---: |
| Original, each of five rounds | 57 → 57 | 61 → 61 |
| Origins | 19 → 57 | 19 → 61 |
| Positive origins | 18 → 57 | 18 → 61 |
| Origins with other changes | 21 → 56 | 21 → 60 |
| Transferred prices | 52 → 52 | 55 → 55 |
| Transfers with other changes | 49 → 49 | 52 → 52 |

Every row uses all 72 models. At fixed LP limits on the 11 unfinished
original cases, all 55 pairs kept the same status, incumbent, bound,
residual and LP count. Four runs of `neos-1396125` changed pivot counts.
Total pivots rose from 3,451,614 to 3,451,886.

The three new forms on 94 generated families and a separate group
of packing trials produced 6,216 pairs. Passes rose from 4,665 to
6,216. The solver used zero LPs, down from 1,653. Solve time
fell from 21.19 to 1.26 seconds, although 3,292 pairs were slower.
On [10,152 private-slack controls](milp-slacks.md), both builds
passed without LPs. Instructions rose 1.34% and solve time rose
from 1.55 to 1.83 seconds.

### Large floating-point spacings

A separate test of `glass4` used 1,133 layouts with deliberately
difficult slack or price representations. The [repair](../src/pdlp/milp/repair/lift.rs)
can intersect periodic intervals for the movements of shared
coordinates. It discards movements that no choice of the private
slacks could accommodate. It checks each proposed point in the
original model. This procedure only searches for a primal point.

| Group | Layouts | Passes before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: |
| [Earlier layouts](milp-placements.md) | 645 | 509 → 629 | 51.67 → 41.41 |
| Additional development cases | 280 | 224 → 272 | 19.85 → 16.74 |
| Reserved cases | 208 | 165 → 198 | 14.05 → 12.68 |

All 34 remaining failures returned `NumericalError`. The residual
limit stayed at `1e-8`. Some opposing rows require incompatible
binary64 slack values. The [spacing check](../scripts/prove_slack_spacing.py)
can establish that obstruction on particular inputs. The other
failures remain open.

## Allocation counts

The [counting allocator](milp-coordinates.md#allocation-counts)
measured the solver alone. The 44 [tables](results/milp/origins/allocations.tsv)
repeated byte for byte. Requested bytes include reallocations. Peak is
the largest number of live bytes during any one solve in the group.

| Group | Pairs | Requests before → after | Bytes before → after | Peak bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| Generated binary costs | 1,152 | 2,677,681 → 69,530 | 1,837,876,468 → 269,346,008 | 4,559,456 → 1,170,436 |
| Difficult covers | 95 | 44,261 → 14,838 | 27,247,979 → 8,185,650 | 400,650 → 171,838 |
| Public models | 424 | 1,060,894 → 693,933 | 2,820,807,807 → 1,079,259,403 | 18,014,136 → 18,014,136 |

All three measures fell on every generated binary cost pair.
Completions rose from 383 to 1,152 and pivots fell from 307,260 to
zero. On the difficult covers, 33 pairs used less memory and the
others tied. Completions rose from 41 to 73. The remaining 22
reached the one-LP limit in both builds.

On the public models 40 more cases finished. The 264 controls
outside the one-LP probes retained the same status, objective,
bound, violation, LP count and pivot count. Their requests fell
1.07% and bytes fell 0.77%. Across all 424 public pairs, requests
rose in 21 cases, bytes in 28 and the peak in 17. Requests rose on
14 `glass4` layouts, four `berlin_5_8_0` layouts, two for
`flugplinf` and one for `graphdraw-domain`.

Across the 1,671 pairs, requests fell 79.43% and requested bytes
fell 71.05%. The sum of per-solve peaks fell 60.86%. The maximum
single-solve peak stayed at 18,014,136 bytes.

## Reproduce the comparison

We compared `c5f76dc9` with `61e8b427` on January 1 using release
builds with `direct`, binary64 and one Apple M5 Pro CPU thread.
We alternated the order of the two builds. Each CLI solve had
one second and a tolerance of `1e-8`. The LP limits in the
[run list](results/milp/origins/runs.tsv) apply in addition. Solve
times exclude parsing and export. Instruction and cycle counts
cover the process. Lower-priority local work ran during some
comparisons. No GPU ran these solves. The structural search relies
on numerical checks, enumeration and integer arguments. Lean replay
does not certify those procedures.

The archive lists [binary hashes](results/milp/origins/binaries.sha256)
and [pass counts](results/milp/origins/passes.tsv). Follow the
[build instructions](milp-coordinates.md#reproduce-the-comparison).
Build both the CLI and the [allocation probe](harnesses/milp_heap.rs)
at each revision. With the new scripts, use
`runs=benchmarks/results/milp/origins/runs.tsv` in the
[replay loop](milp-windings.md#reproduce-the-comparison).

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_milp_forms \
  test_report_milp_forms.SavedComparisons.test_saved_origins \
  test_report_milp_heap.HeapRecord.test_saved_origins_heap \
  test_report_windings.TimetableTrials.test_saved_origins_walks
mise run bench-test
```
