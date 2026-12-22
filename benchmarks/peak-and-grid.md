# Peak assignments, grid loads and fleet scheduling

Apple M5 Pro, Rust 1.100, macOS, release builds with `direct`, one solver
thread and binary64. Some runs overlapped builds. Use timing as evidence
for these inputs and limits only.

## Peak assignments

On [assign1-5-8](results/peak-and-grid/assign.tsv) the original solver
found 212 but stopped at the 2,500-node limit with bound 186.78535.
The partition search in `fcfda33` proved 212 in all five pairs.
Median solve time increased from 349.4 to 427.5 ms. The specialized
search reports zero branch-and-bound nodes and zero simplex iterations.
It does its own enumeration, capped at 2²⁷ visits. This is a gain in
proof quality at higher elapsed cost.

A [paired heap profile](results/peak-and-grid/assign-heap.tsv) at the
same node cap counted 276,409 allocations and 2,370,293 peak live
bytes before, versus 52 allocations and 18,780 bytes after. These
are macOS malloc events with a pdlp stack frame. They exclude parsing,
preexisting buffers, anonymous VM, stack space and allocator overhead.
The two solvers did different work, including 34,197 simplex iterations
on the baseline and zero in the specialized proof.

Each resource pays for the maximum group load over an allowance. Once
the exceptional group has been chosen, identical group sizes and weights
allow fixing a representative of each permutation of the other groups.
The lower bound for each peak includes the ceiling of the average
remaining load. The search also checks job symmetry before skipping
duplicates. It checks the resulting assignment on the original rows.

[Permutations](results/peak-and-grid/perms.tsv) gave 12/12 proofs against
0/12. Both series passed independent point checks. The new points had
zero violation. Median solve times were 429.1 versus 365.1 ms. These
tests exercise ordering on one 26-job instance. Use larger partitions
and genuinely different weights to test generalization.

## Grid loads

Numeric refactorization took 1.68 s across 20 calls in one instrumented
`qssp180` run. The 49 triangular solves took 0.21 s. For independent
balls with at least 2²⁰ entries in the factor, `6526779` starts with
half the previous smoothing and advances at centering decrement 0.1.
It retains the original unsmoothed KKT checks. Linked models and small
factors keep their original parameters. Applying the same tuning to
small factors slowed `qssp60` in a preliminary comparison.

| Model | Median ms before | Median ms after |
| --- | ---: | ---: |
| qssp30 | 23.5 | 23.8 |
| qssp60 | 79.9 | 82.0 |
| qssp90 | 257.5 | 224.3 |
| qssp180 | 2,005.5 | 1,428.1 |

All [three alternating pairs](results/peak-and-grid/repeats.tsv) per
model passed at 1e-6. Both builds passed 5/5 on the
[400 ms qssp90 test](results/peak-and-grid/cutoff.tsv), 24/41 on the
[half-second panel](results/peak-and-grid/screen.tsv), 8/8 at
[1e-8](results/peak-and-grid/tight.tsv) and all
[17 controls](results/peak-and-grid/controls.tsv). The 180 grids
still miss the half-second cutoff. The linked `nql180` timing in the
tight comparison was 5.05 versus 5.21 seconds. The
[objective intervals](packing-and-plates.md#independent-bounds-on-the-180-grids)
are independent of both builds.

## Fleet scheduling

After four short placement probes, `f997dbc` relaxes the selected jobs
to fractional choices with the prescribed machine loads and joint slot
limits. Only a strictly positive separation under checked dyadic
arithmetic excludes a profile. Pivot use is charged to the global
iteration limit. Each LP gets at most 512 pivots and at least half the
total budget is reserved for fallback. The price search has 1,048,576
visits per order. A cutoff leaves the current price possible and allows
up to 4,096 more visits at that price. When just two machines share slots,
test their joint schedule before covering the other machines. A cutoff
in this step cannot rule out any profile.

A trial counts as a proof when the solver reports optimal within the
250 ms comparison limit, the physical schedule and cost pass the
independent check and both cost and bound agree with the reference.
The excess is the sum of returned costs minus reference costs. Bound
shortfall sums the reference minus the lower bound. Smaller is better.

| Trials | Optima | Excess | Bound shortfall |
| --- | ---: | ---: | ---: |
| [Archive](results/peak-and-grid/archive-final.tsv), 4,136 | 4,012 → 4,061 | 2,318 → 1,917 | 89.43 → 22 |
| [Archive repeat](results/peak-and-grid/archive-repeat.tsv) | 4,012 → 4,062 | 2,318 → 1,715 | 89.43 → 21 |
| [Recent](results/peak-and-grid/recent-final.tsv), 300 | 272 → 290 | 527 → 207 | 26.83 → 0 |
| [Recent repeat](results/peak-and-grid/recent-repeat.tsv) | 272 → 290 | 507 → 190 | 28 → 0 |
| [Fresh](results/peak-and-grid/hold-final.tsv), 300 | 290 → 294 | 136 → 148 | 41 → 34 |
| [Fresh repeat](results/peak-and-grid/hold-repeat.tsv) | 289 → 294 | 161 → 148 | 41 → 34 |

The archive uses the [stored baseline](results/recovery/fleet.tsv) and
its HiGHS optima. The first run lost one earlier win on 8740 and gained
50. The repeat retained all earlier wins. Both recent runs used the
[earlier reference costs](results/recovery/repeat.tsv) and alternated
CLI order. The labels `peak` and `final` or `repeat` refer to the
baseline and revised solver. Both orders of 9702, 9705 and 9902 closed
at 540, 584 and 569 respectively, taking 32–59 ms on the repeat.

Fresh seeds start at 10001, 10101 and 10201. They were first run with
the old reference settings. On 10244 HiGHS 1.16.1 reported 722 as
optimal in the original order at feasibility tolerance 1e-8. Both CLIs
produced checked schedules costing 721. SCIP and HiGHS with presolve
disabled returned 721 in both orders. We reran the entire fresh
comparison with HiGHS presolve disabled, retaining the original
tolerances. Both fresh comparisons gained proofs without losing any.
Both orders of 10110, 10145 and 10206 timed out. Aggregate incumbent
quality varied with timing. The reference checks were outside both
timed trials.

## Two-job exchanges

The follow-up in `1f47126` improves feasible schedules when the price
search hands control to branch and bound. It releases two jobs, tries
their placements together and charges each active vehicle once.
Equal-cost moves can make room for a later improvement. A deterministic
tie break and a cap of 8,192 pairs bound the search per new incumbent.
Only points that strictly improve cost and pass the original rows can
replace the incumbent. This heuristic supplies no lower bound.

Starting exchanges immediately changed which nodes the tree explored.
On short timed runs we now reserve the first seven eighths for the tree
unless it reaches the node limit. Longer runs wait at most 250 ms.
A machine with no fee or conflicts represents a skipped job. The parsed
model is reused. A [10-node heap sample](results/peak-and-grid/heap-polish.tsv)
on 10145 in original order had 13,210 versus 13,212 allocations and
2,107,974 versus 2,132,870 peak live bytes. An earlier prototype that
parsed the model again used 13,302 allocations. Both final builds used
10,291 simplex iterations. The heap comparison omits the time limit.

The [paired replay](results/peak-and-grid/exchange-paired.tsv) compares
the solver in `f997dbc` with `1f47126`. It alternates order by seed and
input order, with fresh processes and no concurrent build. It adds
300 cases starting at seeds 10301, 10401 and 10501. Each build ran
both orders under the same limits as above.

| Panel | Cases | On-time optima | Excess cost | Bound shortfall | Total seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Archive | 4,136 | 4,062 → 4,064 | 1,751 → 705 | 21 → 21 | 29.809 → 29.752 |
| 9701–9950 | 300 | 290 → 291 | 204 → 106 | 0 → 0 | 4.598 → 4.569 |
| 10001–10250 | 300 | 294 → 295 | 144 → 60 | 33 → 34 | 3.392 → 3.365 |
| 10301–10550 | 300 | 288 → 288 | 274 → 105 | 0 → 0 | 5.341 → 5.346 |
| Total | 5,036 | 4,934 → 4,938 | 2,373 → 976 | 54 → 55 | 43.141 → 43.032 |

The four additional proofs were on 8666 and 8737 in the original order
and 9809 and 10145 in reverse. No prior proof was lost. Costs improved
on 92 cases. On the only regression, reversed 8804, cost rose from
529 to 538. The lower bound fell from 678 to 677 on 10110 in original
order. Timing and the sequence of incumbents affect both measures.

The [initial run](results/peak-and-grid/exchange-initial.tsv) overlapped
compilation. It reused stored baseline rows for the first 4,736 cases
and timed both builds on the new 300. Both sides reported 4,932 optima,
with three gains and three losses. Both orders of 8824 and reversed
10445 timed out on the new build. Excess fell from 2,400 to 1,092.
The two runs support lower aggregate cost. The difference in proof
counts is sensitive to the deadline.

### Sensitivity to time limits

We selected the 53 seeds with at least one missed proof on either
build in the paired 250 ms comparison. We compared both orders at
[100 and 500 ms](results/peak-and-grid/exchange-limits.tsv) using the
same references. This is a selected group of difficult cases. Each
row below contains 106 trials per build. The last two columns combine
the two orders for each seed. Savings are in objective units.

| Limit | On-time optima | Excess | Bound shortfall | Seeds better / tied / worse | Median saving per seed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100 ms | 1 → 3 | 3,283 → 1,367 | 75 → 73.23 | 53 / 0 / 0 | 34 |
| 250 ms | 4 → 8 | 2,373 → 976 | 54 → 55 | 52 / 0 / 1 | 25 |
| 500 ms | 8 → 12 | 1,423 → 715 | 49 → 51 | 41 / 6 / 6 | 8 |

At 250 ms the largest saving on a single seed was 100 on 8788, out of
1,397 total. The only regression was seven units on 8804. At 500 ms
the largest regression was five units on 8555. These measurements
support a reduction in returned cost across many seeds. Bound quality
and proof counts still depend on the time limit.

## Reproduction

Use the [release build commands](packing-and-plates.md#reproduction).
Save separate executables. Compare the CLI before and after `fcfda33`
for assignment and before and after `f997dbc` for schedules. The fleet
baseline used the peak partition build. Compare CBLIB before and after
`6526779`. For the permutations, shuffle constraint rows for seeds
0–7 and whole columns within each integer or continuous section for
seeds 4–11 with Python's random.Random(seed). Shuffle rows first,
keep the objective and markers in place and use the same generator
for both column sections. Replay with scripts/check_milp.py.

```sh
mise exec -- uv run scripts/compare_miplib_root.py "$before" "$peak" \
  --names assign1-5-8 --nodes 2500 --iterations 10000000 --gap 1e-6 --seconds 60 --repeat 5
mise exec -- python3 scripts/netlib_heap.py "$before" "$peak" --allow-optimal --milp-nodes 2500 --only "$models/assign1-5-8.mps"
mise exec -- uv run scripts/audit_plate_bounds.py "$new" --controls "$old"
compare_grids() {
  mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$old" "$new" "$@"
}
compare_grids --time-limit 0.5 --tolerance 1e-6
compare_grids --time-limit 35 --tolerance 1e-8 --only nql30 nql60 nql90 nql180 qssp30 qssp60 qssp90 qssp180
compare_grids --time-limit 10 --tolerance 1e-6 --only qssp30 qssp60 qssp90 qssp180 --rounds 3
compare_grids --time-limit 0.4 --tolerance 1e-6 --only qssp90 --rounds 5
for v in 7 8 9
do
  mise exec -- uv run scripts/replay_fleet.py "$peak" "$fleet" \
    --no-reference-presolve --share-first-pair --shape "$v" "$((v*5))" 12 \
    --fresh-only --fresh "$((9301+100*v))" --count 50
done
```

For the older seeds use the [archived commands](recovery.md#reproduction).
Use the same 1e-6 target for both CLIs and a one-million-node cap.

For the exchange comparison substitute the two exchange builds and
use `9601+100*v` for the fresh seed starts. For the paired pass, read
`vehicles`, `seed`, `reversed` and `reference` from the initial TSV.
Call `fleet.generate(seed, vehicles, jobs, 12)` with 18 jobs on four
vehicles, 24 on five and five times the vehicle count otherwise.
Enable shared slots on vehicles 0 and 1 for fleets of seven or more.
Generate the text with `fleet.mps`, applying `replay_fleet.reverse`
when indicated. Call `replay_fleet.solve` for each CLI with the stored
reference. Run the new binary first when seed plus order is odd.
For the heap sample use scripts/netlib_heap.py with `--milp-nodes 10
--allow-optimal` on the generated MPS for 10145.

For the sensitivity study, select seeds as above and replace the
`.25` argument to `--time-limit` in the replay command with `.10` and
`.50`. Run the pair at both limits on each input, reversing the build
order at 500 ms. The 250 ms rows come from the full paired run.
