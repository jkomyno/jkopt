# Recovering load and scheduling decisions after reformulation

On six public models, the solver matched all 396 reference answers
at a limit of one LP per run, up from 96. It avoided all 300 LPs
and 960,609 pivots used by the earlier build. On the 24-model
sample, all 1,176 audited checks still passed. The supplied values
accepted 1,127. The difference is one disputed objective across
49 trials.

The [run list](results/milp/restored/runs.tsv) compares `35a37a68`
with `025dcff3` on December 31, 2026. Both [release builds](results/milp/restored/binaries.sha256)
use `direct` and one M5 Pro CPU thread. No GPU ran. For each of
7,126 CLI pairs, both builds got one second per solve with tolerance
`1e-8` and any tighter LP limit in the run list. Run order alternates
within tables. Times exclude parsing and export. Instruction counts
cover the entire process. The harness checks the changes of coordinates
with exact arithmetic. It checks returned points on both the rewritten
model and the original.

## Public models

Each model ran in [six orders](results/milp/restored/public-ordered.tsv)
and four permutations each of 15 more formulations. Changes include
signed scaling, redundant rows, split equalities, odd multiples, slack
variables, a separate objective column, reversed or shifted domains
and [signed copies of variables](results/milp/restored/public-mixed-copies.tsv).
The [one-LP limit](results/milp/restored/public-mixed-shifted.tsv) tests
whether the solver can recover a useful structure before a long search.

| Model | Passes out of 66 | Pivots before | Solve time in ms across 66 runs |
| --- | ---: | ---: | ---: |
| `bppc4-08` | 22 → 66 | 292,439 | 853 → 233 |
| `enlight8` | 26 → 66 | 113,686 | 1,455 → 8 |
| `enlight_hard` | 26 → 66 | 125,585 | 2,442 → 10 |
| `f2gap401600` | 0 → 66 | 234,255 | 742 → 37 |
| `f2gap801600` | 0 → 66 | 157,065 | 1,570 → 67 |
| `pigeon-08` | 22 → 66 | 37,579 | 1,242 → 54 |

Every new run finished without an LP. Total time fell from 8.304 to
0.409 seconds and instructions from 210.83 to 24.79 billion. The
largest residual was below `1.14e-13`. Five pairs used more
instructions and one took longer, all on `bppc4-08`.

## Generated models

The independent checks cover 351 models in 17 families. Of those,
111 ran in all 16 forms, with three orders for the first form.
A further 240 models from different seeds ran in seven layouts each.
The [run list](results/milp/restored/runs.tsv) names every seed. All
trials used a one-LP limit.

| Decisions | Models | Passes | Earlier pivots | Total solve time in ms |
| --- | ---: | ---: | ---: | ---: |
| [Peak loads](results/milp/restored/generated-peak-loads-ordered.tsv) | 54 | 263 → 576 | 10,564 | 152 → 90 |
| [Spacing](results/milp/restored/generated-spacing-ordered.tsv) | 69 | 14 → 714 | 26,523 | 187 → 71 |
| [Full cases](results/milp/restored/generated-full-cases-ordered.tsv) | 84 | 217 → 852 | 59,690 | 647 → 63 |
| [Resource moves](results/milp/restored/generated-load-moves-ordered.tsv) | 144 | 569 → 1,536 | 185,551 | 1,105 → 182 |
| Total | 351 | 1,063 → 3,678 | 282,328 | 2,091 → 405 |

The [peak reference](../scripts/check_peak_loads.py) tries every job
placement. The [spacing reference](../scripts/check_spacing.py)
enumerates ordered subsets and places each job as early as its window
and the preceding jobs allow. The [shipping check](../scripts/check_full_cases.py)
tries every subset of orders and checks divisibility. For
[resource moves](../scripts/check_load_moves.py), the reference
enumerates the smaller problems directly. On larger problems it
uses separate generator prices and a witness to rule out expensive
choices, then enumerates every remaining combination. The solver
receives only the MPS.

The new runs used no LPs, saving 3,205. Across all pairs, instructions
fell from 117.65 to 84.23 billion. They rose on 152 individual trials
and time rose on 19. The largest residual fell from `1.59e-12` to
`2.27e-13`. The [second group of seeds](results/milp/restored/held-load-moves-mixed-copies.tsv)
improved from 516 to 1,680 passes out of 1,680. On
[1,120 controls from other families](results/milp/restored/runs.tsv),
both builds kept every pass with zero LPs. Total solver time rose
from 318 to 323 ms and instructions from 29.76 to 29.84 billion.

## How the solver recovers these formulations

The code uses the coefficients, domains and objective of a model. It
does not read instance names, target values, generator prices or saved
solutions. It tries the following reductions only when their checks
apply. A returned point must also pass the checks on the original rows
and objective after any change of coordinates.

### Peak capacity and spacing

After removing duplicate rows and restoring units, the
[peak calculation](../src/pdlp/milp/peak.rs) gets another chance to find
groups of alternative placements. For example, on a pair of periods,
a subset sum distributes loads that must use one of the two periods.
The calculation can use the least weight of each job and ignore the
other periods. This gives a lower bound. Settling the model still requires a
joint placement that attains the bound. Each load fits in 16 bits. The solver
widens the loads before summation. A model outside the supported range goes on
to the other methods.

A separate [spacing search](../src/pdlp/milp/spacing/placement.rs) handles
jobs with admission prices, time windows and a choice of order for
conflicting pairs. It propagates both earliest and latest times. When
several pairs can still go either way it tries one with little room.
The search can rule out a subset before deciding any order. If every
pair needs a gap, list the jobs in time order and mark the job with
the smallest required gap to any neighbor. For every other job, take
the edge that leads toward the marked one along the line. These edges
are all distinct. Their total length must cover the sum of those jobs'
individual minimum gaps. If even that exceeds the span from the
earliest possible start to the latest possible finish, at least one
job must be declined.

### Private integer totals

An [integer equality](../src/pdlp/milp/integral/totals.rs) can fix
the number of cases on one line once the shared order choices are
known. The solver first uses any applicable integer cuts. For up to
16 remaining binary choices it starts at the cheaper endpoints and
tests the implied totals by exact division. An out-of-range count or
a remainder rules out a whole interval of masks, up to the next change
of a switch in that row. A mask already too expensive need only be
revisited once a set bit can clear.

### Resource moves

The [placement search](../src/pdlp/milp/placement.rs) handles binary
moves with integer costs and loads. An alternative can release load
on some resources and consume it on others. Each oriented row is an
upper bound. Integral loads allow rounding a fractional right-hand
side down even when the row was originally written in the opposite
direction.

With one resource per alternative, the solver tries a common price to
balance total load, followed by moves that strictly reduce overload.
For a feasible assignment, consider a resource with spare capacity
`s`. For an integer divisor `d > s` and weight `w = qd + r`, charge
`q(d − s) + max(0, r − s)` for taking load and credit
`q(d − s) + min(r, d − s)` for releasing it. These are the two
signs of the same rounded inequality. A feasible set of moves cannot
owe more than it releases on that row. Each row can use a different
divisor and nonnegative multiplier. The solver checks whether the sum
of all uncovered savings could reach one unit of cost.

The [second search](../src/pdlp/milp/placement/choices.rs) gives each
resource a separate price, in units of 1/65,536. It also works when an
alternative uses several resources. Each job independently takes the
cheaper option after adding the load prices. Subtract the value of all
available capacity from the resulting minimum. For any feasible
assignment, the gap above this bound is exactly the sum of two
nonnegative terms.

1. For each job taking the other option, add the difference in its
   two priced costs.
2. For each resource, add its price times the unused capacity.

Keep up to 20 jobs with small differences, widening to 32 if needed.
Partial selection in batches retains the smallest excluded difference
without allocating a list as long as the input. If that difference
is `e`, every solution changing an excluded job has gap at least `e`.
An assignment with gap below `e + 65,536` can therefore only be
improved by the retained jobs. The solver searches both alternatives
for them, checking capacity as it goes. It can stop early if the
entire gap is below one integer cost unit.

There is a second way to account for unused capacity. Suppose the
independently cheapest choices fit. A move taking `w` can use at most
`min(s, w)` of the spare capacity on a row. Across simultaneous moves,
the sum of `max(0, w − s)` cannot exceed the released load. To see
this, keep just the moves that take more than `s`. If any remain,
subtract `s` at least once from their total. Charging only the excess
and crediting all releases can rule out improvement even when many
jobs are tied at the cutoff.

To estimate the load at a proposed price, scale the cost difference
by the current smoothing width and clip the result `z` to [−16, 16].
Give each choice a share proportional to `(16 − z)^8` or `(16 + z)^8`.
Three squarings per side give a smooth transition at a tie. Reversing
the choice swaps its two shares. These estimates only suggest prices.
All comparisons that can exclude a better solution use integer arithmetic. An
interrupted search without a proof leaves the other solver paths
available subject to the same overall limits.

## Sample and wider controls

The [ordinary sample](results/milp/restored/sample.tsv), three
[combined changes](results/milp/restored/sample-mixed.tsv), three
[sets of copies](results/milp/restored/copies.tsv) and three
[combined changes with copies](results/milp/restored/mixed-copies.tsv)
give 360 pairs. Another 816 use two seeds across all 16 forms,
including [shifted domains](results/milp/restored/broad-mixed-shifted.tsv)
and [signed copies](results/milp/restored/broad-mixed-copies.tsv),
plus the original and reverse orders.

Both builds returned 833 numerical optima and 343 infeasibility
decisions. Both passed 1,127/1,176 supplied checks and 1,176/1,176
[audited checks](milp-sample.md#why-the-scores-differ). Only
`ic97_potential` separates the two scores. The LP total stayed at
539,917 and pivots at 9,522,527. Solver time moved from 69.82 to
69.57 seconds, with instructions rising from 1,445.37 to 1,448.23
billion. Every new solve took less than 462 ms and the largest
residual stayed below `2.49e-9`. In [72 more trials](results/milp/restored/repeat-sample.tsv)
on [four slower models](results/milp/restored/repeat-mixed.tsv) both
builds passed every check with identical LP and pivot counts.

| 72-model panel at one second | Supplied | Audited | Timeouts | Numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [Original, each of three rounds](results/milp/restored/compact.tsv) | 54 → 54 | 58 → 58 | 14 → 14 | 0 → 0 |
| [Copies](results/milp/restored/wider.tsv) | 54 → 54 | 58 → 58 | 14 → 14 | 0 → 0 |
| [Combined changes](results/milp/restored/compact-mixed.tsv) | 48 → 54 | 52 → 58 | 19 → 13 | 1 → 1 |
| [Combined with copies](results/milp/restored/wider-mixed.tsv) | 47 → 53 | 51 → 57 | 19 → 13 | 2 → 2 |

The six gains in each combined panel are the six public models above.
Both combined panels still report a numerical error on `glass4`, and
the one with copies reports another on `sp98ir`. In the latter panel
`ran14x18-disj-8` also times out. In a separate diagnostic, projecting
the plan costing 3,712 back to the rewritten rows gave a residual of
`1.00000016e-8`, just over the limit. The [exact feasibility issue](milp-transport.md)
also remains. Across the 432 timed pairs in the table, five incumbents
and 43 bounds improved. None worsened.

### Progress at fixed limits

At [64 LPs](results/milp/restored/fixed.tsv) the original 72 kept all
objectives and bounds, with 49 supplied and 53 audited passes. LPs
fell from 1,307 to 1,293 and pivots from 109,629 to 102,981. Only
`neos-1396125` needed more pivots, up 16. In 20 comparisons at
[other caps](results/milp/restored/repeat-bounds.tsv) the objectives
and bounds also held. On [`tr12-30`](results/milp/restored/repeat-other.tsv)
the incumbent was still 130,967 and the bound 130,153 after 1,800 LPs.

In [136 additional controls](results/milp/restored/pump-limit.tsv),
audited passes rose from 99 to 109. Pivots fell from 315,828 to
271,751. Eight incumbents and 11 bounds improved. On one
[rewritten `neos-4954672-berkel`](results/milp/restored/pump-stress-mixed-complement.tsv)
the incumbent stayed at 4,729,575 but the bound weakened from
1,698,879 to 1,692,253 at 64 LPs. A [six-round check](results/milp/restored/recheck-units.tsv)
found two gains and two declines in the bound. The
[original forms](results/milp/restored/recheck-loads.tsv) kept every
bound. Without a timer the [same two models](results/milp/restored/heap-check-units.tsv)
matched on all four rewritten runs, including their pivot counts.
A fixed LP limit still permits timing differences inside a heuristic.

## Allocation counts

The [allocation probe](milp-coordinates.md#allocation-counts) records
Rust allocations during the solve, excluding parsing. Bytes are
decimal MB. The peak is the largest live total for one solve in the
group. These runs use an LP cap without a timer. Both repetitions
of each table matched byte for byte.

| Model group | Pairs | Allocation requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Original panel, 64 LPs](results/milp/restored/heap-original.tsv) | 72 | 510,086 → 499,541 | 538.39 → 518.70 | 7.78 → 7.78 |
| [Combined sample, one LP](results/milp/restored/heap-mixed.tsv) | 24 | 24,034 → 24,034 | 54.50 → 54.50 | 11.64 → 11.64 |
| [Combined with copies, one LP](results/milp/restored/heap-copies.tsv) | 24 | 27,101 → 27,101 | 64.55 → 64.55 | 18.01 → 18.01 |
| [Fourteen harder models](results/milp/restored/heap-check-heap-hard.tsv) | 42 | 992,732 → 992,711 | 1,318.65 → 1,318.65 | 7.79 → 7.79 |
| [Two additional controls](results/milp/restored/heap-check-units.tsv) | 4 | 305,620 → 305,620 | 1,136.67 → 1,136.67 | 12.55 → 12.55 |
| [Six public models](results/milp/restored/heap-public-ordered.tsv) | 108 | 390,003 → 30,956 | 1,553.28 → 54.45 | 3.75 → 1.93 |
| [Generated models](results/milp/restored/heap-load-moves-ordered.tsv) | 594 | 162,929 → 35,197 | 150.10 → 22.20 | 0.70 → 0.34 |

Across 868 pairs, requests fell in 724, bytes in 734 and the peak
in 701. All other counts stayed equal. The largest savings came
from avoiding LPs. On the 42 harder controls both builds ran 2,688
LPs and 211,464 pivots. That comparison saved 21 requests and about
7.5 kB.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/restored/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision. Check the
reference generators and replay the recorded grids with the same
thread settings.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_peak_loads test_check_spacing test_check_full_cases \
  test_check_load_moves test_check_tree_choices test_check_adjacent_covers
mise run bench-test
```
