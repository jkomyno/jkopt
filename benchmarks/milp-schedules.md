# Rectangles with release times and placement choices

Jobs occupy axis-aligned rectangles for fixed durations. Every pair
must be separated on at least one of the two spatial axes or in
time. The objective weights the finish times. A job can keep its
space for a further fixed interval after finishing. Each start
uses its own coordinate origin. The [reader](../src/pdlp/milp/rectangles/read.rs)
checks that after subtracting these origins the separation in time
depends only on the earlier job. The resulting jobs can all start
at time zero in the new coordinates. Arbitrary release windows need
a different argument.

## When cells suffice

Suppose the largest width and largest height define a common
cell that fits `nx` times across and `ny` times down. Require every
job to be strictly wider than the room width divided by `nx + 1`
and taller than its height divided by `ny + 1`. Place points at
all intersections of these equal interior cuts. Each job contains
a point strictly inside it. Concurrent jobs need distinct points,
so at most `nx * ny` can run at once. Conversely any assignment to
that many cells has a valid spatial placement.

The [solver](../src/pdlp/milp/rectangles/lanes.rs) uses this reduction
for at most four cells and 24 jobs. In one cell, running job `i` before
job `j` adds `duration_i * weight_j` to waiting cost. Sorting by
duration divided by weight achieves the cheaper order for every
pair at once. Only the partition remains unknown.

- Assign jobs to cells in this order. Compare sorted cell loads
  to avoid exploring equivalent assignments. Swapping durations
  and weights and reversing the order preserves all pair costs.
  A long run of ties can be cheaper to process from the other end.
- [Price the remaining jobs](../src/pdlp/milp/rectangles/lanes/prices.rs)
  by offering a rebate for taking each one. Independent cells
  may omit or duplicate jobs. Their minima plus one rebate per
  job bound every partition from below. Each subset costs an
  affine function of the cell's previous load. The minimum is
  concave, so interpolation between sampled lower bounds is safe.
- Equal rates give a squared-load objective up to constants.
  [Reachable loads](../src/pdlp/milp/rectangles/lanes/balance.rs)
  exclude impossible totals. For given job counts per cell,
  [linear lower bounds](../src/pdlp/milp/rectangles/lanes/counts.rs)
  price the loads. Sorting durations against these prices minimizes
  the linear part without an LP.

The cell search has a shared limit of 500,000 visits. The alternate
[placement search](../src/pdlp/milp/rectangles/orient.rs) can check
several start schedules together. It revisits a collision when one
of its endpoints has moved. Sweeping the boundaries of forbidden
regions can eliminate many possible positions before branching.
A result must lift to the full input with the predicted cost. These
structural arguments have no Lean replay.

## Independent checks

The [2,184 development cases](schedules.tsv) include equal rates,
near ties, large coefficients and unequal footprints. The original
MPS has a recorded SHA-256 digest. The [independent checker](../scripts/check_schedule_sample.py)
recomputes the waiting cost of the stored assignment. It then
uses integer rebates and full integer time tables to look for a
strictly cheaper partition. In 2,067 cases the independent minima
suffice. For the other 117 it lists 89,119 possible cell contents
in total and rules out a cheaper disjoint cover. The MILP input
contains neither the answer nor the rebates.

After freezing `b457e065` we used 64 new seeds starting at
`99178413` for each of four shapes. The 256 schedules have
five to ten jobs. For every subset the checker tries every possible
last job in one cell. A second enumeration tries every partition
into cells. This calculation makes no assumption about rate order.

## Paired results

We compared `d373b410` and `b457e065` on an Apple M5 Pro, one CPU
thread, one second per solve. Process instructions include parsing.
The solver's clock excludes parsing. Repeated layouts in these
tables share inputs.

| Inputs | Pairs | LP limit | Passes before → after | Pivots before → after | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Development, original | 2,184 | 1 | 75 → 2,184 | 2,528,903 → 0 | 93.38 → 0.70 |
| Development, combined rewrites with price transfers | 2,184 | 1 | 75 → 2,184 | 5,631,511 → 0 | 231.98 → 2.54 |
| Every 19th in each panel, both layouts | 234 | 100,000 | 10 → 234 | 5,699,887 → 0 | 224.46 → 0.16 |
| New schedules, four layouts | 1,024 | 1 | 423 → 1,023 | 1,451,515 → 1,081 | 12.74 → 0.24 |

All 4,368 development trials finished without solving an LP,
down from 4,218 LPs. The baseline stopped at the LP cap 4,205
times and returned 13 numerical errors. Instructions fell 96.71%
and cycles 94.90%. Instructions rose in 62 pairs and 44 solves
took longer. The maximum final residual was below `1.75e-10`.
With the larger LP allowance, the baseline ran out of time
183 times and returned 41 numerical errors. The new build
solved all 234 without an LP.

### Reversing individual coordinates

One fresh case, `schedule_sample-serial-99178427`, returned a
numerical error in both builds. A position with two allowable
values had been replaced by `1 − x`. This changes a difference
into a sum even though both variables still encode positions.
A further rewrite of each development case gave three more
misses at the LP cap.

The [geometry reader](../src/pdlp/milp/rectangles/geometry.rs)
uses the largest possible shortfall of a separation to infer
the room dimension. A sum requires the two coordinates to point
in opposite directions. A difference requires the same direction.
The reader tracks these relations as it joins groups on each
axis and rejects conflicting directions. The original signs
are used again when checking the final positions.

In `8f0f7de2` the 1,024 fresh trials and the 2,184 additional
rewrites all finished at zero LPs. The 3,208 comparisons used
2.74% fewer instructions in total, though 2,118 used more.
Solve time fell from 2.68 to 2.45 seconds and rose in 1,593
pairs. The [small spatial test](../src/pdlp/milp/rectangles/tests.rs)
checks all 256 orientations of eight coordinates against exhaustive
placement, including a separate inconsistent-sign control.

## Allocation checks

The [heap probe](harnesses/milp_heap.rs) counts only the solve,
with a one-LP limit and no clock. Each table repeated byte for byte.
Peak means the largest live heap observed in any solve in the row.

| Comparison | Pairs | Requests before → after | Requested bytes | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| Common cells, development | 4,368 | 30,915,855 → 269,832 | 496,355,868,973 → 2,176,487,414 | 8,246,500 → 891,384 |
| Common cells, fresh | 1,024 | 3,369,606 → 70,504 | 13,360,658,970 → 103,123,035 | 1,317,496 → 282,123 |
| Independent orientations | 3,208 | 303,465 → 274,373 | 1,862,867,125 → 1,447,282,315 | 5,275,267 → 584,932 |
| Compact coordinates | 2,567 | 67,247 → 64,678 | 348,679,009 → 293,767,809 | 890,544 → 890,544 |

The last comparison uses `8f0f7de2` and `10418b73`. It covers the
original 2,184 cases, 117 price rewrites, 256 new schedules with
changed origins and ten public layouts. The solver stores only
the two coordinates per job when merging axes. It uses 16-bit
column indices in spatial comparisons. Every pair needed fewer
requests and bytes, and 2,294 had a lower peak. Every objective,
bound, violation, LP count and pivot count matched. Process
instructions fell 0.41% overall and rose in 936 pairs. Solve
time fell 1.73% overall and rose in 422 pairs.

## Public controls

The [public sample](milp-sample.md) ran in 21 formulations with
three orders per formulation. This comparison from `d373b410`
to `b457e065` kept every status, objective, bound, residual,
LP count and pivot count. All 1,512 trials passed the audited
checks. Of these 1,449 passed the supplied checks. The difference
comes from [one reference](milp-sample.md#why-the-scores-differ).

On `neos-4338804-snowy` the two builds needed no LP. Every layout
used fewer instructions and less solve time. Across all 63
comparisons instructions fell 76.58% and solve time fell from
11.97 to 3.66 seconds. Across the entire panel instructions fell
12.15% and solve time fell 10.53%, from 77.75 to 69.57 seconds.
Individual instruction counts rose in 845 trials and times rose
in 709. Another 63 comparisons on the same model with the heap
probe saved one request each and kept peak live bytes unchanged.

The compact reader also ran on 21 further sample layouts. Both
builds passed 504 audited and 483 supplied checks. Every status,
objective, bound, residual, LP and pivot count matched.
Instructions rose 0.01% and solve time fell 0.26%.

## Reproduction

The [run list](results/milp/schedules/runs.tsv) names the builds
and options for each table. Use it with the
[replay loop](milp-windings.md#reproduce-the-comparison).
The [binary hashes](results/milp/schedules/binaries.sha256),
[pass counts](results/milp/schedules/passes.tsv) and
[allocation changes](results/milp/schedules/allocations.tsv)
cover all comparisons.

```sh
mise exec -- uv run scripts/check_schedule_sample.py
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --baseline "$BASELINE" --panel schedule-small --seed 99178413 \
  --count 64 --form mixed-origins --orders 7724349 --nodes 1 > cases.tsv
mise exec -- python3 scripts/report_milp_forms.py cases.tsv \
  --panel schedule-small --seed 99178413 --count 64 \
  --form mixed-origins --orders 7724349 --nodes 1
mise run bench-test
```
