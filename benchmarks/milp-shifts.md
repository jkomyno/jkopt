# Scheduling jobs on a shared resource

In 15 orders and rewrites of [`csched007`](results/milp/shifts/sample.tsv),
median solver time fell from 315.36 to 185.14 ms. On the original
model, allocation calls fell from 288 to 14. The solver also handled
resource capacities up to 59,517 in 624 trials with irregular loads.
All 624 passed at the one-LP cap, up from zero.

We compared `512ae6bb` with `6073fc07` on December 30, 2026. Each
solve used a `direct` release build, one M5 Pro CPU thread, no GPU,
a one-second deadline and tolerance `1e-8`. The runner alternated the
two builds, checked the changes of coordinates in rational arithmetic
and verified points on the input and the original model. Solver time
excludes parsing and export. Process instructions include both. See the
[run list](results/milp/shifts/runs.tsv) and
[binary digests](results/milp/shifts/binaries.sha256).

## Reducing the work per schedule

Each job chooses a start in a window, occupies a fixed amount of the
resource for consecutive slots and pays for starting after its due date.
The objective minimizes either total delay or the largest delay.

- In a [chain of resource balances](../src/pdlp/milp/neighborhood/project/calendar/balances.rs),
  a choice adds its load once and removes it when it finishes. The solver
  reads those two endpoints directly. It checks every start window,
  duration, load, cost and balance. This avoids creating one matrix entry
  for every occupied slot. Disjoint groups of windows can be solved
  separately. Other systems can use the general projection.
- [Capacity reduction](../src/pdlp/milp/neighborhood/project/calendar/read.rs)
  looks for a small capacity `k ≤ 64`. For original capacity `C` and
  each demand `w`, set `q = ceil(k w / C)`. Require
  `k w ≤ C q < (k + 1) w`. Summing over any active set proves both
  directions. If the new sum is at most `k` then the old sum fits.
  If it is at least `k + 1` the old sum exceeds `C`. This works even
  when batch sizes vary. When it fails, a sorted list of job demands
  lets the solver find all jobs that fit with at most 64 thresholds,
  regardless of the capacity. The original amounts are used to recover
  the answer.
- The [event search](../src/pdlp/milp/neighborhood/project/calendar.rs)
  first spends at most 8,192 trials and at most a quarter of its budget
  using just the earliest possible delays. If this leaves work, it
  [prices busy slots](../src/pdlp/milp/neighborhood/project/calendar/bound.rs).
  Floating point proposes prices. The solver recomputes the bound in
  integers, rounding every signed charge down. For large capacities
  it keeps 11 more fractional bits until after multiplication.
- Two [exchange tests](../src/pdlp/milp/neighborhood/project/calendar/exchange.rs)
  skip equivalent or more expensive sequences. Two available jobs with
  equal durations and loads can trade starts when the deadlines and
  delay costs allow it. Adjacent jobs with equal loads can put the
  shorter one first if both windows permit the swap and the delay saved
  covers the increase. This reduces the sum of starts in a tie.
- For jobs of at most nine slots the solver remembers
  [128 partial schedules](../src/pdlp/milp/neighborhood/project/calendar/history.rs)
  in 6 KiB on the stack. At a new release, the next eight slots capture
  all remaining work from earlier starts. Given the same time and
  pending jobs, a cheaper prefix occupying no more of any slot can take
  the same suffix. Ties use the sum of start times. Collisions can evict
  a record, and pruning requires the full comparison. Each new cost
  ceiling starts with an empty table.

These reductions apply to a projection with at most 64 jobs and 256
slots. A checked feasible schedule must attain the projected optimum
on the full problem. An interrupted search cannot certify an optimum.

## Sample and wider controls

| Comparison | Pairs | Supplied | Audited | Solver seconds | Billion instructions |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Sample](results/milp/shifts/sample.tsv) and rewrites | 360 | 345 | 360 | 23.50 → 21.57 | 472.76 → 445.14 |
| [Four slowest](results/milp/shifts/repeat-sample.tsv) and [combined changes](results/milp/shifts/repeat-mixed.tsv) | 72 | 72 | 72 | 20.06 → 17.76 | 383.97 → 351.05 |
| [Original, three rounds](results/milp/shifts/compact.tsv) | 216 | 159 | 171 | 54.24 → 53.20 | 1,163.61 → 1,146.01 |
| [Combined changes](results/milp/shifts/compact-mixed.tsv) | 72 | 42 | 44 | 31.25 → 30.91 | 661.83 → 655.55 |
| [Signed copies](results/milp/shifts/wider.tsv) | 72 | 54 | 58 | 18.10 → 17.75 | 372.08 → 366.79 |
| [Combined changes with copies](results/milp/shifts/wider-mixed.tsv) | 72 | 41 | 43 | 32.79 → 32.44 | 685.06 → 678.61 |

Both builds passed the same cases. The sample combines six ordinary
orders and repeats with three runs each of
[shifted rewrites](results/milp/shifts/sample-mixed.tsv),
[signed copies](results/milp/shifts/copies.tsv) and
[rewrites with copies](results/milp/shifts/mixed-copies.tsv).
The [disputed reference](milp-sample.md#why-the-scores-differ) on
`ic97_potential` accounts for all 15 differences between scores.
Both builds used 160,483 LP solves and 2,827,007 pivots. The changes
saved 27.43 billion instructions on `csched007` alone. Overall 189
of 360 runs were faster and 171 slower. In the additional 72 pairs,
median `csched007` time fell from 311.24 to 183.31 ms, while
`qnet1` rose from 168.22 to 172.66 ms with unchanged LP and pivot
counts.

Each original round still had 15 timeouts. Median gaps at the deadline
rose slightly on `gen-ip002`, `gen-ip054`, `neos17` and `mas76`.
The two combined rewrites each had 27 timeouts. Both builds reported
numerical errors on `glass4` in both rewrites and `sp98ir` with copies.

At [64 LPs](results/milp/shifts/fixed.tsv) on the original 72 and
[20 higher limits](results/milp/shifts/repeat-routes.tsv) across the
`repeat-` tables, status, objective, bound, residual and LP count
matched in all 92 pairs. Two models used more pivots. `neos-1396125`
used two more at 64 LPs and 1,185 more at 120 LPs.
[`berlin_5_8_0`](results/milp/shifts/repeat-stages.tsv) used 14 more
at 4,000 LPs. The 20 higher limits took 13.63 and 13.67 seconds.

## Public schedules

The [ordinary and reordered inputs](results/milp/shifts/schedule-ordered.tsv)
and 15 more formulations in the run list give 66 pairs per model.
Changes include row signs, scales, order, duplicate rows, split
equalities, slack variables, a separate cost column, reversing binary
decisions, moving their integer domains and splitting a column across
two variables. Both builds passed all 198 trials with zero LPs.
Every pair used less time and fewer instructions. The maximum
residual in both builds was below `3.5e-13`.

| Model | Median ms | Total seconds | Billion instructions |
| --- | ---: | ---: | ---: |
| `csched007` | 311.53 → 182.80 | 20.62 → 12.08 | 308.33 → 187.64 |
| `csched008` | 250.74 → 146.41 | 16.57 → 9.68 | 289.56 → 170.14 |
| `csched010` | 207.94 → 89.29 | 13.75 → 5.91 | 213.47 → 90.24 |
| All three | | 50.94 → 27.68 | 811.36 → 448.02 |

## Generated models

The [independent reference](../scripts/check_shift_windows.py)
visits jobs in release order and tries every start. It uses the original
demands in every slot. As soon as no later job can use a slot, it drops
that part of the load profile. Two identical remaining profiles have
the same possible continuations, so it keeps the cheaper one. The
[reference tests](../scripts/test_check_shift_windows.py) include
brute force checks and separate HiGHS solves.

The scheduling cases use 24 to 48 jobs, durations of one to five
slots and three to eight possible starts. Some pairs of jobs share
loads and durations with different deadlines. The same schedule can
appear as explicit capacity rows or a running balance. The larger
cases multiply demands by a common unit or perturb each batch
independently. The irregular cases draw capacities between 257 and
61,440 with either unrestricted loads or many similar loads.
Counts include rewrites and repeats of the same inputs.

| One LP at most | Pairs | Passes | Pivots | Solver seconds | Billion instructions |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Small](results/milp/shifts/small-ordered.tsv) | 1,440 | 1,440 → 1,440 | 0 → 0 | 7.75 → 1.25 | 225.37 → 63.56 |
| [Batches](results/milp/shifts/large-ordered.tsv) | 504 | 0 → 504 | 435,784 → 0 | 35.53 → 0.27 | 833.93 → 18.67 |
| [Irregular](results/milp/shifts/irregular-ordered.tsv) | 504 | 0 → 504 | 421,285 → 0 | 39.50 → 0.41 | 933.89 → 21.23 |
| [Fresh seeds](results/milp/shifts/fresh-irregular.tsv), three families | 360 | 120 → 360 | 205,573 → 0 | 16.87 → 0.29 | 399.49 → 16.00 |
| All scheduling trials | 2,808 | 1,560 → 2,808 | 1,062,642 → 0 | 99.65 → 2.23 | 2,392.68 → 119.45 |

There were 420 generated inputs before the changes of coordinates.
Every new solve finished before the first LP and the largest residual
was below `4.3e-14`. All 1,248 previous misses hit the LP limit.
Of 2,808 pairs, 57 took longer, 40 used more instructions and 30
increased both. Six of those 30 were the direct peak case at seed
`314545`. For example, in the original order the new solver took
3.35 ms to certify the optimum. The previous solve stopped after
1.67 ms with the problem open.

A further 512 controls used fresh
[deliveries](results/milp/shifts/held-deliveries.tsv),
[renewals](results/milp/shifts/held-renewal.tsv) and
[other models](results/milp/shifts/held-general.tsv)
with mixed changes and signed copies. Both builds passed all 512 with
zero LPs. They took 0.118 and 0.109 seconds in total.

## Allocation counts

We [counted allocation requests](milp-coordinates.md#allocation-counts)
during each solve, excluding MPS parsing. Reallocations count again.
The last column reports the largest simultaneously live allocation
total for a single solve. Units are decimal MB. These measurements
exclude the stack and process overhead. We ran each of the 13 paired
tables twice, with no deadline, and required identical output.

| Input, LP cap | Pairs | Requests | Total MB | Maximum live MB |
| --- | ---: | ---: | ---: | ---: |
| [Original, 64](results/milp/shifts/heap-original.tsv) | 72 | 599,359 → 597,873 | 1,648.46 → 1,642.89 | 9.84 → 9.84 |
| [Sample with combined changes, 1](results/milp/shifts/heap-mixed.tsv) | 24 | 24,415 → 24,129 | 56.92 → 54.81 | 11.64 → 11.64 |
| [Sample including copies, 1](results/milp/shifts/heap-copies.tsv) | 24 | 27,486 → 27,177 | 66.91 → 64.80 | 18.01 → 18.01 |
| [Public schedules, 1](results/milp/shifts/heap-schedule-ordered.tsv) | 54 | 19,840 → 3,987 | 134.81 → 32.59 | 2.13 → 0.87 |
| [Generated schedules, 1](results/milp/shifts/heap-small-ordered.tsv) | 432 | 1,231,213 → 82,414 | 22,629.18 → 119.63 | 6.28 → 0.32 |

The last two rows sum multiple forms in the run list. All 54 public
scheduling comparisons reduced all three allocation measures. On the
original `csched007` they fell from 288 to 14 requests, 2,234,537 to
127,734 bytes requested and 1,341,460 to 82,112 bytes live at peak.
Status, objective, bound, violation, LP count and pivot count were
identical across all 120 controls. All 432 generated pairs
reduced all three measures. None of the 606 pairs increased any of
them. The maximum over all inputs remained 18.01 MB. On the 96
large and irregular cases in this probe, 2,734,679 pivots disappeared.
Those counts differ from the timed trials because the probe uses
fewer inputs and the solver has no deadline.

The two rewritten allocation controls cover the 24-model sample.
The [full rewritten panel](milp-routes.md#allocation-counts)
had previously hit numerical errors in this probe on `glass4`.
We kept the full panel in the timed comparisons.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/shifts/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision to repeat the
allocation probes. Check the independent references and the saved grids
with the same thread settings.

```sh
mise exec -- uv run --no-project --python 3.12 --with highspy==1.16.1 --with numpy==2.5.5 \
  python -m unittest discover -s scripts -p 'test_check_shift_windows.py'
mise run bench-test
```
