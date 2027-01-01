# Optional reservations and repriced inventory

On the 24-model MILP sample, the new solver passed **24/24 audited
checks** in each of 297 trials per model. The supplied checks accepted
**23/24**. On the wider panel, `berlin_5_8_0` finished for the first
time in this comparison. The solver proved an objective of 62 on all
72 additional layouts.

## How the solver handles shared reservations

In [an optional network](../src/pdlp/milp/paths/choices.rs), accepting
a set of jobs can require at least one of several separations. A job
can earn a different reward from its neighbors or share a switch
with other jobs. A booking covering several days can use a different
order each day. The solver chooses one set of bookings for all days.

1. Recover integer ticks and clock directions from the rows. A switch
   raises a lower bound on a difference of two clocks. Even the weaker
   bound holds unconditionally. Merge repeated clauses only after
   checking the signs, alternatives and threshold of each one.
2. [Close the mandatory network](../src/pdlp/milp/paths/choices/network.rs)
   once. Keep the clocks at optional endpoints. A path through the origin
   costs two table lookups. Its length is the sum of an upper and a lower
   bound, with the upper bound negated. This saves an update to every
   affected pair each time one endpoint moves.
3. [Search for a feasible selection](../src/pdlp/milp/paths/choices/search.rs)
   by testing each independent block. A positive cycle rules out one
   direction. A single surviving option forces an order. If a common
   vector of latest starts satisfies all remaining groups, stop there.
   Otherwise branch on the group with the fewest options.
4. Save the [conflicting sets](../src/pdlp/milp/paths/choices/cuts.rs)
   of rewards that explain a contradiction. Each set requires dropping
   at least one reward. A collection of disjoint sets costs at least
   the sum of their cheapest omissions. This bound can discard a branch
   before another timing check. Restore the selected switches and
   original clock coordinates, then check every input row.

### Detecting overload after shifting the clocks

For `m ≥ 3` mutually exclusive jobs, let `w[i,j]` be the required
start-to-start lag when job `i` comes first. The
[window test](../src/pdlp/milp/paths/choices/capacity.rs) uses

```text
scale = m (m − 2)
shift[i] = −sum over j ≠ i of (w[i,j] + (m − 1) w[j,i])
z[i] = scale x[i] + shift[i]
```

Changing each clock by an independent offset changes every `z` by
the same constant. In these coordinates the smallest outgoing lag
of a job gives a safe processing time when positive. The corresponding
intervals must be disjoint. If even a preemptive schedule misses a
deadline, the longest jobs in the overloaded window give a conflict
without exploring all their possible orders.

Repeated exclusions once hid this test. The first implementation
finished all 13,608 schedule trials used during development, yet took
48.21 seconds against 11.63 for the baseline, which often stopped at
the LP cap. After merging duplicates the same trials took 3.47
seconds. The final comparison adds 306 models with fresh seeds.

We also isolated the duplicate check by comparing the builds
immediately before and after that change. Across 1,206 pairs,
the optima and bounds agreed. Solve time fell from 22.55 to
0.90 seconds and instructions fell 90.04%. Of these pairs, 224
took longer. Residuals increased in 46 pairs, by at most `3.70e-13`.

## Why repricing can lose an optimum

A charge on an inventory bill can move along the equality defining
the bill. Multiplying the new price by a unit charge may need more
bits than a single binary64 value holds. For example, a price of
1.5 times the stored binary64 coefficient for 2.94 loses low bits.
The [reader](../src/pdlp/milp/flow/cyclic/read.rs) now adds the rounded
product and the residual of a fused multiply-add on the same integer
grid. It declines values that underflow or fall off that grid.

Two cost transfers on `neos-3627168-kasai` exposed this in the sample.
A separate [400-pair check](results/milp/optional/runs.tsv) used
100 development orders and 100 more orders, each with and without
additional changes. At one LP, passes rose from 388 to 400.
All 400 reached 988,585.62 without a relaxation.

## Independently scored generated cases

We used 1,314 scheduling models and 254 inventory models. The
[generator](../scripts/check_optional_paths.py) tries all clock
values on small networks. On reservations it computes the earliest
finish for each subset, tracking the last location when there is
travel. A booking has to work on every day it covers. The
[inventory reference](../scripts/check_stock_cycles.py) checks
the costs separately. The [run list](results/milp/optional/runs.tsv)
identifies every seed, transformation and repetition.

Each solve had one second and at most one LP relaxation. Times
include the searches that stopped at that cap. The comparison
covers related versions of the same inputs.

| Inputs | Pairs | Passes before → after | LPs before | Pivots before | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Scheduling, development | 13,608 | 2,198 → 13,608 | 12,347 | 2,367,289 | 11.45 → 3.47 |
| Scheduling, fresh seeds | 5,814 | 966 → 5,814 | 5,446 | 815,036 | 3.82 → 1.27 |
| Split inventory bills | 1,638 | 0 → 1,638 | 1,638 | 633,926 | 4.69 → 0.35 |
| Inventory controls | 640 | 640 → 640 | 0 | 0 | 0.211 → 0.214 |
| **Total** | **21,700** | **3,804 → 21,700** | **19,431** | **3,816,251** | **20.18 → 5.30** |

The new build used zero LPs and zero pivots throughout this table.
It still checked the graph, searched selections and validated each
point. The largest residual was `4.55e-13`. The slowest solve took
114.35 ms. Process instructions fell 31.37% and cycles fell 28.15%.
On the 3,804 pairs that both passed, solve time fell from 1.019
to 0.542 seconds. Overall, 503 pairs took longer and 507 used
more instructions.

The 306 fresh models use new seeds drawn after the last solver
change. Each appears once in its original form and once in each
of 18 reformulations. They include 144 cases with independent
clock reversals. The development cases include forms that exposed
missed optima or slowdowns. We kept these failures in the comparison.

## Allocation counts

We repeated [5,048 pairs](results/milp/optional/allocations.tsv)
twice with the [counting allocator](milp-coordinates.md#allocation-counts).
Every table repeated byte for byte. The counts measure allocations
within the solver. Peak is the largest live allocation total in a
single solve. Requested bytes include reallocations.

| Cases | Pairs | Requests | Requested bytes | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| Generated schedules | 3,942 | 2,925,947 → 403,598 | 1,960,911,392 → 286,810,680 | 1,760,098 → 468,824 |
| Generated inventory | 762 | 524,168 → 88,492 | 643,856,256 → 60,857,762 | 858,908 → 571,948 |
| `berlin_5_8_0` at 2,048 LPs | 72 | 20,182,283 → 4,679 | 20,594,833,501 → 52,931,170 | 6,615,776 → 981,292 |
| Other public checks | 272 | 972,490 → 690,424 | 1,603,773,170 → 1,002,488,755 | 18,014,136 → 18,014,136 |

No pair increased its request count, total requested bytes or peak
live bytes. Generated requests fell 85.74% and bytes fell 86.65%.
The [original reservation model](results/milp/optional/heap-fixed.tsv)
used 24 requests and 521,140 bytes against 32,445 requests and
21,157,889 bytes at 64 LPs. The other public checks include the
original and reversed reservations and the two inventory price
transfers. The two builds gave identical records on the remaining
268 pairs.

## Results on public models

The [sample](milp-sample.md) includes 17 optimization problems and
seven infeasible instances. We ran 297 comparisons per model,
covering 292 distinct pairs of transformation and order. The
last 18 used new seeds after the solver was frozen. Both builds
passed all 432 audited checks on these fresh inputs.

| Sample metric | Before | After |
| --- | ---: | ---: |
| Supplied references | 6,829 / 7,128 | 6,831 / 7,128 |
| Audited references | 7,126 / 7,128 | 7,128 / 7,128 |
| LP relaxations | 2,501,089 | 2,498,855 |
| Pivots | 53,411,619 | 53,317,269 |
| Solve seconds | 357.07 | 354.91 |

The [reference for `ic97_potential`](milp-sample.md#why-the-scores-differ)
accounts for every remaining rejection. On the two recovered inventory
trials, both at seed `86936461`, the solver finished within 4.2 ms.
Every other pair had the same status, objective, bound, residual,
LP count and pivot count. The largest residual was `4.66e-10`.
On these 7,126 already solved pairs, instructions rose 0.01% and
solve time fell 0.05%. Most of the aggregate change came from
the two recovered timeouts.

### Optional reservations on the wider panel

The [72 additional trials](results/milp/optional/runs.tsv) on
`berlin_5_8_0` used four orders of each of the 18 forms. Every
baseline solve timed out. Every new solve reached the optimum of
62 in under 40 ms. All residuals were below `6.83e-13`.
The solver avoided 272,123 LPs and 2,981,794 pivots. It used
95.51% fewer process instructions and 96.28% fewer cycles.
Total solve time fell from 72.02 to 2.49 seconds.

### Wider controls

The only new completion on the 72 original inputs was
`berlin_5_8_0`. Each of five rounds finished with 53 optima,
eight infeasibility results and 11 timeouts.

| 72-model run | Supplied checks | Audited checks | Timeouts after |
| --- | ---: | ---: | ---: |
| Original, each round | 56 → 57 | 60 → 61 | 11 |
| Mixed shifts | 56 → 57 | 60 → 61 | 11 |
| Mixed signed copies | 55 → 56 | 59 → 60 | 12 |
| Transferred costs | 51 → 52 | 54 → 55 | 17 |
| Mixed transfers | 48 → 49 | 51 → 52 | 20 |

Over five original rounds, process instructions fell 6.91% and
solve time fell 6.63%, from 73.40 to 68.54 seconds. Excluding
the new completion, the changes were 0.19% and 0.02% decreases.
The 55 searches that timed out on both builds returned the same
incumbents. At a difference above `1e-8`, 16 bounds strengthened
and 11 weakened. The weaker bounds occurred on `gmu-35-40` (3),
`gmu-35-50` (2), `mas74` (2), `gen-ip002` (2), `gen-ip054` (1)
and `mas76` (1).

For the 12 models with a baseline timeout we also imposed the
same LP limits on both builds, with five runs per limit. The
[128](results/milp/optional/effort-128.tsv),
[2,048](results/milp/optional/effort-2048.tsv) and
[16,384](results/milp/optional/effort-16384.tsv) limits put each
model below its one-second cutoff. The new build finished all five
reservation runs. All 55 remaining pairs had identical status,
incumbent, bound, residual and LP count. They used 0.07% more
pivots, 0.35% more instructions and 0.09% more solve time.
Only `neos-1396125` varied in pivots. It used 2.84% more
instructions and took 3.16% longer.

At [64 LPs](results/milp/optional/fixed.tsv) the original panel
rose from 56 to 57 audited passes. In
[reverse order at 32 LPs](results/milp/optional/reverse.tsv) it
rose from 55 to 56. Both gains were on `berlin_5_8_0`.

## Reproduce the comparison

The [run list](results/milp/optional/runs.tsv) and
[binary hashes](results/milp/optional/binaries.sha256) identify the
inputs and builds for [722 CLI tables](results/milp/optional/passes.tsv)
and [145 allocation tables](results/milp/optional/allocations.tsv).
Compare `9065e295` to `c5f76dc9`. The
`ablate-` rows instead use `27741ba5` as their baseline to isolate
the effect of merging repeated disjunctions.

We ran release binaries with `direct` on one Apple M5 Pro CPU thread.
The limit was one second per CLI solve, with tolerance `1e-8`. The
builds alternated first position. Solve times exclude parsing and
export. Instruction counts cover the full process. Other local work
ran at lower priority during some trials. No GPU ran these solves.
Independent enumeration, integer arithmetic and checks of the input
rows support these results. Lean replay does not certify the new
search procedures.

Use the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and set `runs=benchmarks/results/milp/optional/runs.tsv` in the
[replay loop](milp-windings.md#reproduce-the-comparison).
Build the [allocation probe](harnesses/milp_heap.rs) for `9065e295`
and `c5f76dc9`.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_report_optional_paths test_check_stock_cycles test_check_milp_forms \
  test_report_milp_forms.SavedComparisons.test_saved_optional_paths \
  test_report_milp_heap.HeapRecord.test_saved_optional_paths_heap
mise run bench-test
```
