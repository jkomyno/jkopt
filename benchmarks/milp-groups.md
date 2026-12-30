# Grouping, scheduling and binary choices

At a cap of one LP, the solver closed all 329 trials on seven public
models and all 2,812 trials on 518 generated inputs before the first
LP. The previous build closed 101 and 496 respectively at that cap. The 24-model
sample kept its score. Across 15 runs per model, both builds passed
345/360 with the supplied references and 360/360 with the audited ones.

We compared `6073fc07` with `92edd138` on December 30, 2026. Both
used release builds with `direct`, one M5 Pro CPU thread, a one-second
deadline, tolerance `1e-8` and no GPU. Trials alternate which build goes
first. We check the reformulations in rational arithmetic and validate
solutions on both the generated formulation and the original model.
Solver time excludes parsing and export. Process instructions include
both. See the [run list](results/milp/groups/runs.tsv) and
[binary digests](results/milp/groups/binaries.sha256).

## Which work can we avoid?

A [change of coordinates](../src/pdlp/milp/units.rs) can hide an
assignment or a choice of job order. A row can run in either direction,
a bit can mean either decision, and two sides of a range can encode two
different implications. The solver checks exact ratios of binary64
coefficients and uses the signs and incidence of the rows to propose
orientations. A failed structural check leaves the general solver
available. A useful lower bound can survive an unsuccessful attempt
to close a gap. A reconstructed point still needs to pass the original
checks. A numerical solve may have a nonzero interval within tolerance.

- [Two job chains](../src/pdlp/milp/chains.rs) can be merged by
  advancing either chain one job at a time. For each pair of prefix
  lengths the solver keeps the schedules with competitive completion
  times and costs. If a later predecessor need not impose the latest
  start, it keeps the outstanding release times as well. Two rolling
  layers share space. Directed rounding separates optimistic times
  from feasible start times.
- [Single-machine schedules](../src/pdlp/milp/schedule.rs) can use one
  bit per pair of jobs or a pair of linked bits. Disjoint release
  windows separate searches. A supporting line for each job gives a
  weighted sequencing bound. Exchanges and a table of 256 prefixes
  skip dominated orders. A hash collision alone never prunes a prefix.
- [Fixed-size selections](../src/pdlp/milp/cardinality/selection.rs)
  use the smaller of the included and excluded sets. Given how many
  slots remain, the least and greatest possible activity in each row
  can rule out a partial choice before any LP work.
- [Peak loads](../src/pdlp/milp/peak_partition.rs) use a bound on the
  average load in the remaining groups. [Proportional penalties](../src/pdlp/milp/proportional.rs)
  become independent once the total load is fixed. The solver skips
  totals unreachable by the differences in job weights. It prices the
  remaining totals without job conflicts before building a list of
  compatible assignments for the most promising totals.
- [Binary products](../src/pdlp/milp/products.rs) can share one or two
  continuous factors. A supporting plane bounds the cost of each switch
  setting over a region. With up to 14 switches and additional budgets,
  a [table of bits](../src/pdlp/milp/products/patterns.rs) records
  which assignments of the two halves can appear together. This lets
  each vertex reuse budget checks.
- [Overload costs](../src/pdlp/milp/overflow.rs) give a cheap bound by
  pricing each job. Capping its price by its minimum marginal cost
  after two placements lets each nonempty bin minimize over just one
  or two jobs. The bound still covers larger sets. Identical bins
  share price calculations. A separate [subset search](../src/pdlp/milp/overflow/subsets.rs)
  handles up to 12 jobs.
- [Max-min allocations](../src/pdlp/milp/allocation/bundles.rs) give
  every remaining item to the highest bidder for an optimistic bound
  on total utility. Giving more weight to people with fewer opportunities
  can reveal competing claims on the same items. A separate count of
  how many items each person needs can reject a branch even when
  total utility appears sufficient.

## Public models

Each model has two [ordinary orders](results/milp/groups/public-ordered.tsv)
and three orders of each of 15 rewrites. The changes include row signs
and scales, split equalities, redundant rows, explicit slacks, an
auxiliary cost variable, reversed bits, translated integer domains
and linked copies. The table counts audited passes. Times are medians
over all 47 pairs, including unsuccessful runs.

| Model | Audited passes | Median ms | Billion instructions in total |
| --- | ---: | ---: | ---: |
| `supportcase26` | 17 → 47 | 102.73 → 0.37 | 78.94 → 1.93 |
| `assign1-5-8` | 14 → 47 | 3.59 → 316.39 | 137.41 → 324.77 |
| `mad` | 14 → 47 | 100.79 → 2.52 | 92.71 → 3.50 |
| `neos-3046615-murg` | 14 → 47 | 104.24 → 0.21 | 87.13 → 1.48 |
| `neos-3754480-nidda` | 14 → 47 | 5.98 → 2.07 | 49.53 → 2.82 |
| `neos-911970` | 14 → 47 | 101.54 → 4.68 | 101.70 → 7.85 |
| `opt1217` | 14 → 47 | 1.52 → 0.13 | 2.35 → 1.44 |

The supplied score rose from 70 to 235. The 94 differences in the
new build are `supportcase26` and `neos-3754480-nidda`. The
[audit](hillclimb.md) and [opt-in values](exact/miplib.tsv) are
separate from the published references. The maximum residual fell
from `3.5953e-10` to `5.5422e-11`. Total solver time fell from
21.74 to 15.38 seconds and instructions from 549.77 to 343.79 billion.
There were 39 slower trials and 44 with more instructions.

The sharp increase on `assign1-5-8` comes from 33 formulations where
the old build spent 0.11 seconds in total before giving up at one LP.
The new build spent 10.47 seconds finishing them. All 14 previously
successful trials improved on both measures, from 5.83 to 4.43 seconds
in total.

## Generated models

The generators vary job sizes, separations, resource coefficients,
capacities, preferences, ordering choices and budget constraints.
They cover 37 families. Most reference values come from direct
enumeration or dynamic programming. Some large cases have independent
lower bounds with matching assignments.

| Reference | Pairs | Passes | Solver seconds |
| --- | ---: | ---: | ---: |
| [All chain interleavings](../scripts/check_merges.py) | 304 | 34 → 304 | 16.855 → 0.028 |
| [Fixed-size subsets](../scripts/check_selections.py) | 228 | 70 → 228 | 1.847 → 0.025 |
| [Labelled groups and load shares](../scripts/check_group_costs.py) | 228 | 51 → 228 | 0.088 → 0.040 |
| [Partitions and rounded means](../scripts/check_group_costs.py) | 228 | 49 → 228 | 0.158 → 0.066 |
| [Job starts](../scripts/check_job_starts.py) | 228 | 16 → 228 | 11.433 → 0.028 |
| [Longer schedules and release windows](../scripts/check_job_starts.py) | 228 | 4 → 228 | 14.913 → 0.053 |
| [Products and loss intersections](../scripts/check_product_bounds.py) | 304 | 131 → 304 | 0.214 → 0.147 |
| [Budgeted products](../scripts/check_weighted_products.py) | 228 | 13 → 228 | 0.140 → 0.066 |
| [Unrestricted assignment with overloads](../scripts/check_overloads.py) | 304 | 53 → 304 | 1.869 → 0.047 |
| [Allocation utilities](../scripts/check_fairness.py) | 304 | 65 → 304 | 0.051 → 0.022 |
| [Larger allocations](../scripts/check_fairness.py) | 228 | 10 → 228 | 0.057 → 0.019 |

The first 296 inputs have eight orders or rewrites each. The 222 fresh
inputs have two mixed rewrites with reversed bits each. Passes rose
from 452 to 2,368 in the first group and from 44 to 444 in the second.
Every previous miss hit the one-LP limit. In total, 2,539 LP solves
and 1,456,662 solver iterations disappeared. The maximum residual
fell from `2.4720e-11` to `3.4106e-12`. Solver time fell
from 47.62 to 0.54 seconds and instructions from 1,196.00 to 65.81
billion. Among the 2,812 pairs, 170 took longer, 354 used more
instructions and 153 increased both.

Another 632 controls cover [deliveries](results/milp/groups/control-deliveries.tsv),
[renewals](results/milp/groups/control-renewal.tsv),
[schedules](results/milp/groups/control-shifts.tsv) and
[other models](results/milp/groups/control-general.tsv).
All passed in both builds without LPs. They took 0.220 and 0.227
seconds respectively.

## Sample and wider controls

| One second per solve | Pairs | Supplied | Audited | Solver seconds | Billion instructions |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Sample, 15 runs each](results/milp/groups/sample.tsv) | 360 | 345 → 345 | 360 → 360 | 21.39 → 21.37 | 445.13 → 445.49 |
| [Four slower sample models](results/milp/groups/repeat-sample.tsv) | 72 | 72 → 72 | 72 → 72 | 17.47 → 17.49 | 351.05 → 351.15 |
| [Wider, three rounds](results/milp/groups/compact.tsv) | 216 | 159 → 159 | 171 → 171 | 53.31 → 52.51 | 1,128.16 → 1,107.12 |
| [Signed copies](results/milp/groups/wider.tsv) | 72 | 54 → 54 | 58 → 58 | 17.76 → 17.50 | 365.78 → 358.14 |
| [Combined changes](results/milp/groups/compact-mixed.tsv) | 72 | 42 → 47 | 44 → 51 | 30.94 → 24.13 | 645.79 → 496.97 |
| [Combined with copies](results/milp/groups/wider-mixed.tsv) | 72 | 41 → 46 | 43 → 50 | 32.47 → 25.73 | 674.36 → 528.56 |

The sample includes three orders twice, then three runs each of
[translated domains](results/milp/groups/sample-mixed.tsv),
[signed copies](results/milp/groups/copies.tsv) and
[rewrites with copies](results/milp/groups/mixed-copies.tsv).
The reference on [`ic97_potential`](milp-sample.md#why-the-scores-differ)
accounts for all 15 disagreements. Both builds used 160,483 LP solves
and 2,827,007 iterations. The maximum new solver time was 452 ms or
less. There were 130 faster and 230 slower calls. The four slower
models split evenly, 36 faster and 36 slower, across the extra
ordinary and [rewritten](results/milp/groups/repeat-mixed.tsv) runs.
There is no clear sample speed change.

Each original wider round still missed 15 models at the deadline.
The combined rewrites each went from 27 timeouts to 20, gaining the
same seven public models listed above. `glass4` still reported a
numerical error under both rewrites, as did `sp98ir` with copies.
Neither scoring method lost a pass in any of these comparisons.

## Partial searches

The [feasibility pump](../src/pdlp/milp/pump.rs) takes short first-order
steps toward an integer assignment. It now avoids high-accuracy
polishing of temporary distance objectives and stops after repeated
unsuccessful improvements to a feasible point. It checks every
candidate and contributes no bound. When the continuous variables
are private to single equalities, [projection](../src/pdlp/milp/reduce/singletons.rs)
can also eliminate explicit bounded slacks.

- On [`22433`](results/milp/groups/pump-limit.tsv) at 64 LPs, the
  previous build found the right value but left the gap open in all
  20 trials. The new build closed all 20 in 59 LPs each. Median solve
  time fell from 136.72 to 64.99 ms. Across [three orders and three
  repeats](results/milp/groups/pump-plain.tsv) with the usual deadline,
  both builds reached 21,477 in every run. LP solves fell from 816 to
  564, iterations from 58,539 to 40,113 and time from 1.34 to 0.67 seconds.
- At [64 LPs on the original 72](results/milp/groups/fixed.tsv),
  supplied passes rose from 48 to 49 and audited passes from 52 to 53.
  No objective or bound weakened. LP count fell from 1,342 to 1,337.
  Iterations rose from 114,667 to 117,817 while instructions fell from
  72.63 to 65.69 billion. The iteration counter includes first-order
  steps and simplex pivots. On [`tr12-30` in three orders](results/milp/groups/pump-bar.tsv)
  it rose from 18,711 to 43,544. Two points improved, but all three
  solves still hit the cap.
- Across 56 pairs on 14 models with [four changes of coordinates](results/milp/groups/pump-stress-complement.tsv)
  at the same cap, audited passes rose from two to 18. There were
  26 better points, none worse, and 19 stronger bounds. The two
  weaker bounds were on `22433`. With reversed bits the lower bound
  fell from 21,341 to 21,339 and [with additional changes](results/milp/groups/pump-stress-mixed-complement.tsv)
  from 21,413.55 to 21,360.72. The incumbent stayed at 21,477.
- At 20 higher limits the audited count rose from one to two. The
  bound on [`neos17`](results/milp/groups/repeat-spread.tsv) after
  3,000 LPs slipped from 0.07207249 to 0.07130705, with the same
  incumbent. Both builds returned 0.07130705 in all [five repeats](results/milp/groups/repeatcheck-spread.tsv)
  and in the untimed allocation probe. The initial result remains in
  the tables.

## Allocation counts

We [counted allocations](milp-coordinates.md#allocation-counts)
during solves on the original 72, two sample rewrites and subsets
of the public and generated trials. We also reran `neos17` without a
deadline. All 31 paired tables were identical across two runs. A
reallocation counts as another request. Total MB sums the requested
bytes. Peak MB is the largest simultaneously live allocation total
during any solve in the row. These decimal totals exclude MPS parsing,
stack storage and process overhead.

| Problem set and LP cap | Pairs | Requests | Total MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Original, 64](results/milp/groups/heap-original.tsv) | 72 | 597,873 → 535,610 | 1,642.89 → 758.46 | 9.84 → 9.84 |
| [Sample with combined changes, 1](results/milp/groups/heap-mixed.tsv) | 24 | 24,129 → 24,152 | 54.81 → 55.27 | 11.64 → 11.64 |
| [Sample including copies, 1](results/milp/groups/heap-copies.tsv) | 24 | 27,177 → 27,198 | 64.80 → 65.26 | 18.01 → 18.01 |
| [Public, 1](results/milp/groups/heap-public-ordered.tsv) | 98 | 4,051,984 → 25,257 | 32,476.98 → 45.99 | 9.80 → 1.07 |
| [Generated, 1](results/milp/groups/heap-sequences-ordered.tsv) | 296 | 743,538 → 35,178 | 3,761.84 → 16.78 | 7.75 → 0.32 |
| [`neos17`, 3,000](results/milp/groups/heap-check-spread.tsv) | 1 | 514,996 → 515,009 | 514.89 → 514.92 | 2.94 → 2.94 |

The public and generated rows combine several tables in the run list.
All three measures fell in 96 of the 98 public trials. The other two
were unchanged. Every generated pair used no more memory on any of
these measures. Across all 515 pairs, requests rose in 25, bytes in 28
and peak bytes in three. The three peaks were all on `fhnw-binpack4-4`,
including a rise from 125,312 to 166,768 bytes on the original model.

The probe uses no wall-clock limit, which changes the work of the
feasibility pump. On `tr12-30` at 64 LPs, the point worsened from
172,791 to 175,319 with an unchanged lower bound of 123,558.
The timed trial on the same input improved from 218,815 to 212,495.
Neither setting closed the gap.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/groups/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision. Check the
independent references and the saved grids with the same thread
settings.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_fairness test_check_group_costs test_check_job_starts \
  test_check_merges test_check_overloads test_check_product_bounds \
  test_check_selections test_check_weighted_products
mise run bench-test
```
