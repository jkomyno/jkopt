# Solver regression checks on December 27 and 28

## Results after the repairs

Across five paired rounds on 160 models, strict passes rose from
**410 to 465 out of 800**. The repaired solver retained every
baseline pass in the same round. The [December 26 comparison](hillclimb.md#results-by-problem)
reached 450 and the [first replay](#first-full-replay-after-the-fixes)
reached 455. The next two reached 460. The fourth through seventh
reached 465. The comparison below pairs `1c9a633` with `4dc4c76`.
All builds ran on one Apple M5 Pro CPU thread.

| Family | Per-call limit | Earlier passes | Current passes | Misses per round on `4dc4c76` |
| --- | ---: | ---: | ---: | --- |
| [Compact MILP](results/repair/mip-cumulative.tsv) | 1 s | 130/360 | 165/360 | 36 timeouts, three rejections |
| [Continuous cones](results/repair/cone-final.tsv) | 0.5 s | 150/205 | 155/205 | 10 timeouts |
| [Mixed-integer cones](results/repair/misocp-final.tsv) | 1 s | 130/235 | 145/235 | 16 reference misses, two node limits |

The 800 pairs use the original order of each model. We alternated
which binary ran first. The additional node limits, order changes
and memory comparisons below bring the total to 2,700 solver calls.
The compact panel includes development cases. These measurements
describe the tested inputs, machine and limits.

### Integer costs and bounds at one second

Seven models gained a verified answer in every round. The new
proofs cover `bppc4-08`, `mad`, `neos-2652786-brda`,
`neos-2657525-crna`, `neos-3627168-kasai`, `neos-5140963-mincio`
and `supportcase20`. Median round time fell from 44.80 to 36.80 s.
The runs still include 36 timeouts and three rejected results per round.

| Comparable metric | Better medians | Tied medians | Worse medians | Better trials | Tied trials | Worse trials |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cost | 16 | 44 | 0 | 80 | 220 | 0 |
| Bound | 26 | 37 | 0 | 129 | 186 | 0 |
| Gap | 26 | 34 | 0 | 129 | 171 | 0 |

All comparable individual trials held or improved. The
[previous replay](#sixth-full-replay) had two weaker one-second
bounds on `neos17`. Its median rose from 0.07363396 to 0.07371344
on this run. Both builds tied on cost and bound at the fixed limit
of 2,698 nodes in all five pairs.

The [start-time repair](starts.md) raised the one-second median
bound on `csched010` to 358 and cut its median cost to 436. At one
second the `csched007` median cost fell from 398 to 362.

On `neos-3754480-nidda` only the baseline had a checked estimate
in all five rounds. The more recent result failed the reference check,
so the three median comparisons omit that model.

The three rejected MILP bounds exclude archived objectives. Separate
audits of [`noswot`](solver-followup.md#independent-proof-of-the-optimum-on-noswot),
[`supportcase26`](milp-23.md#why-the-official-audit-fails) and
[`neos-3754480-nidda`](hillclimb.md#the-integral-optimum-of-neos-3754480-nidda)
explain the differences. All three still count as failures.

Each row below identifies a previous loss in a five-round median,
including those that appeared in the first replay. The two comparisons
in a row have their own baseline measurements. Read each cell as
`1c9a633` followed by the other build. Lower costs and higher bounds
are better here. All 17 medians improved on the latest run.

| Model | Metric | Earlier comparison | Earlier medians | Latest medians |
| --- | --- | --- | ---: | ---: |
| `csched007` | Cost | Second replay | 398 → 400 | 398 → 362 |
| `markshare2` | Cost | Dec 26 | 28 → 41 | 28 → 25 |
| `neos-3627168-kasai` | Cost | First replay | 1,035,508.42 → 1,037,927.18 | 1,057,101.34 → 988,585.62 |
| `neos-4954672-berkel` | Cost | First replay | 3,311,158 → 3,326,404 | 3,390,426 → 3,004,124 |
| `aligninq` | Bound | Dec 26 | 2,705.09 → 2,704.93 | 2,706.36 → 2,707 |
| `csched007` | Bound | First replay | 290.547 → 290.546 | 290.55 → 293 |
| `csched010` | Bound | Dec 26 | 356.08 → 355.93 | 356.31 → 358 |
| `gen-ip002` | Bound | Dec 26 | -4,819.49 → -4,819.52 | -4,819.25 → -4,818.79 |
| `gen-ip054` | Bound | Dec 26 | 6,784.55 → 6,784.54 | 6,784.81 → 6,785.19 |
| `graphdraw-domain` | Bound | Dec 26 | 12,783.33 → 12,782.61 | 12,786.93 → 12,788.5 |
| `mas74` | Bound | Dec 26 | 10,906.13 → 10,903.06 | 10,910.32 → 10,916.32 |
| `mas76` | Bound | Dec 26 | 39,364.23 → 39,363.43 | 39,369.96 → 39,377.93 |
| `misc07` | Bound | Dec 26 | 2,119.37 → 2,117.14 | 2,132.14 → 2,155 |
| `neos-3627168-kasai` | Bound | Dec 26 | 952,339.31 → 952,253.51 | 952,437.98 → 988,585.62 |
| `neos-4954672-berkel` | Bound | First replay | 1,756,660.21 → 1,741,550.44 | 1,744,812.9 → 1,995,823.62 |
| `neos-5140963-mincio` | Bound | Dec 26 | 10,752.43 → 10,749.71 | 10,802.27 → 14,393 |
| `qnet1` | Bound | Dec 26 | 15,855.06 → 15,854.06 | 15,881.74 → 15,882.61 |

### Equal node limits

The [36 fixed limits](results/repair/mip-nodes.tsv) come from
the December 26 runs. Both builds had three seconds to reach each cap.
Every reported point passed the original constraints. The largest
violation was below `2.41e-9`. In all 180 pairs, the later build
held or improved each metric. Costs fell in 60 pairs. Bounds rose in
80 and gaps narrowed in 80. For example, at 78,700 nodes the cost on
`markshare2` fell from 28 to 25. On `mas74` the [reordered controls](#rechecking-both-orders-and-the-shuffle)
also kept or improved both cost and bound.

| Work counted | Models | Median total before | Median total after | Median paired change |
| --- | ---: | ---: | ---: | ---: |
| All caps | 36 | 28.7229 s | 25.6017 s | −11.16% |
| Same number of nodes on both builds | 33 | 25.8600 s | 25.5914 s | −1.50% |

All five round totals fell in both comparisons. The first includes
three new proofs before branching on [`bppc4-08`](peak-loads.md),
[`neos-3627168-kasai`](#cyclic-inventories-with-shared-suppliers)
and [`neos-5140963-mincio`](#ordered-assignments). The second
excludes all 15 pairs on these models. Equal node counts can still
involve different cuts, LPs and search paths.

The largest increase in median time was on `csched010`, up 49.4%
at 950 nodes. Its cost fell from 491 to 436 and its bound rose from
355.52 to 358. In the [scheduling comparison](starts.md#how-soon-did-the-solver-reach-the-previous-result)
against `4344207`, 128 nodes already sufficed to improve the earlier
cost while matching the bound. Solve time also rose 13.3% on
`ran14x18-disj-8`, 19.6% on `neos-4954672-berkel` and 14.9% on
`tr12-30`. All three returned cheaper points and stronger bounds.
See the [earlier checkpoints](#time-to-the-earlier-cost-and-bound).
Times rose 0.69% on `misc07` with a stronger bound and 0.22% on
`ic97_potential` with the same cost and bound.

### Separate integer panel

We also reran [12 other models](results/repair/orion-local.tsv)
in original, reversed and shuffled order. Each order rose from
20 to 25 passes out of 60. All 15 new proofs came on
[`k16x240b`](freight.md), at 11,393. Six of 24 comparable cost
medians improved, eight of 33 bounds rose and eight of 24 gaps
narrowed. On [`iis-glass-cov`](covers.md),
the original-order median cost fell from 25 to 21, the bound rose
from 14 to 16 and the gap narrowed from 44% to 23.81%.

Two individual bounds and gaps worsened on `neos-4736745-arroux`.
With shuffle 741607 in round two the gap rose from 78.79% to 79.08%
after 821 and 908 nodes. In reverse order in round three it rose
from 79.90% to 80.04% after 847 and 959 nodes. The costs tied.
The root bounds already differed after cuts. Over all five pairs
the median bound improved on the shuffle and tied in reverse.

[Holding the number of cut rounds fixed](#matching-cut-rounds-and-node-counts-on-arroux)
removed both differences at matched node counts. The public cases
have informed development. An independent
[Orion comparison](orion.md) still needs fresh inputs.

The table counts models whose **median worsened** relative to the
same baseline build. Each row uses fresh baseline timings and five
alternating pairs. The separate panel counts each input order once.
A missing or rejected value on either side keeps that comparison
out of the table. The [per-model report](README.md#run-a-benchmark)
lists incomplete sets and the number of checked rounds on each side.

| Comparison | Compact cost | Compact bound | Compact gap | Separate cost | Separate bound | Separate gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Dec 26](hillclimb.md#results-by-problem) | 1 | 11 | 10 | 0 | 3 | 2 |
| [First replay](#first-full-replay-after-the-fixes) | 2 | 2 | 2 | 0 | 0 | 1 |
| [Second](#second-full-replay) | 1 | 0 | 1 | 0 | 2 | 1 |
| [Third](#third-full-replay) | 0 | 0 | 0 | 0 | 1 | 0 |
| [Fourth](#fourth-full-replay) | 0 | 0 | 0 | 0 | 0 | 0 |
| [Fifth](#fifth-full-replay) | 0 | 0 | 0 | 0 | 1 | 1 |
| [Sixth](#sixth-full-replay) | 0 | 0 | 0 | 0 | 0 | 0 |
| Latest | 0 | 0 | 0 | 0 | 0 | 0 |

### Matching cut rounds and node counts on arroux

The [170 additional calls](results/repair/cut-limits.tsv) used the
four node counts around the two weaker one-second bounds. Each
limit had five alternating pairs per setting. Costs matched throughout.
Root separation can use a fifth of the time limit. Raising the time
allowance can change the number of cuts and the subsequent search.

| Time allowance | Root cut rounds | Calls reaching the node cap | Better / tied / worse bounds |
| --- | ---: | ---: | ---: |
| 3 s | 19 | 0/40 | 0 / 19 / 1 |
| 3 s, repeated at 821 | 19 | 0/10 | 0 / 5 / 0 |
| 1.4 s | 9–11 | 27/40 | 13 / 7 / 0 |
| 3 s, fixed at four rounds | 4 | 40/40 | 0 / 20 / 0 |
| 3 s, fixed at five rounds | 5 | 40/40 | 0 / 20 / 0 |

The first three rows used `1c9a633` and `4dc4c76`. In the first two
rows all calls timed out at 20 nodes. One reverse-order gap in the
first row rose from 69.44% to 69.52%. At 1.4 s both builds reached
the cap in 11 pairs. The counts include every pair even when one
or both builds timed out. Gap comparisons agreed with the bound
comparisons throughout.

For the last two rows we capped `mir::Rounds::new` in diagnostic
builds of both revisions. The `+cap4` and `+cap5` suffixes identify
the only change, limiting the initial number of enabled rounds to
four or five. Each call reached both requested limits. Both builds
returned the bounds below at both node counts within each order.
These controls isolate the search with the same cut budget. They
leave the two original timed losses in the comparison.

| Input order | Node limits | Four rounds | Five rounds |
| --- | --- | ---: | ---: |
| Shuffle 741607 | 821 and 908 | 98,564,125.00 | 100,954,790.34 |
| Reverse | 847 and 959 | 101,370,493.94 | 103,714,780.92 |

To repeat, use the [node comparison](#repeating-a-fixed-cap)
with `benchmarks/results/climb/orion-local.tsv`, `--panel orion`,
`--names neos-4736745-arroux`, `--order 741607` or `--order reverse`,
and the matching `--seconds` and `--node-limit` values above.

### Cone checks and peak memory

The [41-model comparison](results/repair/cone-final.tsv) retained
150 earlier passes and added five on `db-shear-wall`. The median
round fell from 7.124 to 6.558 s. Among 50 common timeouts, the
largest residual fell in 45 pairs and tied in five. The median
overrun across all timeouts fell from 39.99 to 2.35 ms. On the
150 common passes, only `qssp90` changed, with a gap of
2.500943e-9 after 2.500941e-9. Both meet the 1e-6 tolerance.

The highest resident set size fell from 495.1 to 425.2 MB. On
[eight memory controls](results/repair/cone-memory.tsv), comparing
`e0a0a96` with `4dc4c76` directly, the peak fell from 613.4 to
424.9 MB. In both of these eight-model runs the peak came on
`db-plate-yield-line-fox`.

### Mixed-integer cone results

Both builds returned feasible points on all 235 original-order
[trials](results/repair/misocp-final.tsv). Each round gained eight
numerical closures and three strict passes. Of the 45 closed cases,
16 still missed the published objective tolerance. The median round
fell from 11.146 to 7.020 s. The two remaining cases,
`100_0_2_w` and `100_0_4_w`, reached 100,000 nodes with cost
intervals about 2,319.18 and 380.38 wide.

The ten power schedules also ran in reverse and two seeded column
orders. All 200 pairs across four orders had cheaper feasible points,
stronger bounds and smaller gaps. The reference checks and node
limits stayed in force. Numerical closure supplies no Lean proof.

### Linear and quadratic programs

Both builds passed all [91 LPs and 138 QPs](#linear-and-quadratic-controls)
in each round. The [QP changes](quadratic-setup.md) reduced setup
and iteration costs on the affected cases. Across all 229 models,
`4dc4c76` exported the same primal and dual coordinates as `77aab08`.

### Reproduce the comparison

Build the release CLI and `cblib` harness with `direct,threads`
and the `misocp` harness with default features on each revision.
Use the [compact commands](hillclimb.md#repeating-the-compact-comparison)
and [frozen inputs](orion.md#local-check-on-the-frozen-inputs).
For [matched node limits](#repeating-a-fixed-cap) omit `--names`
and keep the December 26 cap source. Use the [continuous cone](hillclimb.md#final-half-second-cone-comparison)
and [mixed-integer cone](hillclimb.md#final-one-second-mixed-integer-cone-comparison)
commands with the new pair of binaries. For the memory comparison,
use `e0a0a96` as the earlier build and restrict the continuous run
to the eight names in the [memory table](results/repair/cone-memory.tsv).

To verify the saved counts and flag any lost pass or deterioration
at fixed node limits, run the first command. The other commands
print individual model medians, including incomplete comparisons.

```sh
mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair \
  --node-source benchmarks/results/climb/mip-cumulative.tsv --fail-on-loss
mise exec -- python3 scripts/report_miplib_progress.py compact \
  benchmarks/results/repair/mip-cumulative.tsv --medians
mise exec -- python3 scripts/report_miplib_progress.py orion \
  benchmarks/results/repair/orion-local.tsv --medians
```

The sections below give the individual experiments in order,
including trials that failed or traded time for a stronger bound.

## Fixed work on integer models

The [paired measurements](results/repair/steps.tsv) use release CLIs
with `direct,threads` on one Apple M5 Pro CPU thread. The first two
series repeat the comparison of `1c9a633` and `e0a0a96`. The latter
has the solver code present at `e243367`. At a fixed number of nodes
the median costs rose from 28 to 41 on `markshare2` and from
11,801.19 to 11,978.80 on `mas74`. A node count includes child
probes and neighborhood LPs. It does not account for all presolve
or factorization work.

For each change we used five alternating pairs per model, identical
input bytes and tolerance 1e-8. Each fixed cap is 80% of the lowest
node count in the [original ten calls per model](results/climb/mip-cumulative.tsv),
rounded down. The three-second ceiling left time to finish every cap.
Rows with `series=time` use a one-second limit instead.
Every reported point passed the original input checks. The largest
violation in these measurements was 7.86e-10.

| Change and revision | Pairs | Better cost | Better bound | Median paired time change |
| --- | ---: | ---: | ---: | ---: |
| Reuse the certified box minimum, `c2c45d6` | 25 | 0 | 0 | −0.86% |
| Contiguous small simplex exchanges, `350ee79` | 25 | 0 | 0 | −2.53% |
| Reuse branch scores until the next probes, `285bb0e` | 35 | 0 | 0 | −0.57% |
| Recover integer multiples in continuous totals, `6a77406` | 25 | 5 | 10 | −0.06% |
| Avoid repeated candidate checks, `2b73c3c` | 35 | 0 | 0 | −0.37% |
| Contiguous prices for small dense LPs, `b109352` | 35 | 0 | 0 | −1.65% |

All remaining cost and bound comparisons in these six rows tied.
Each time change is the median of `100 × (after / before − 1)`
over the listed pairs. The model selections differ. Adding these
percentages would give a misleading estimate of the overall change.
Small differences can be noise.

An invoice constrained to equal five times a whole order count can
only change in multiples of five. Including the right side in the
divisor also handles nonzero constants conservatively. Only a
continuous total with an integral domain at its cheapest endpoint
and a unit coefficient in its defining equality can get this
stronger step. For `misc07` the final bound rose from 2,076 to
2,090, and for `aligninq` from 2,700 to 2,701. On `markshare2`
the cost fell from 41 to 38, leaving a gap to the earlier 28.

With contiguous pricing the medians on `mas74` and `mas76` fell
3.9% and 4.0%. The sparse controls `misc07` and `pk1` took
0.5% and 0.3% longer. The dense copy is limited to 512 KiB per
simplex instance. Nonfinite multipliers still take the sparse path
to avoid multiplying missing entries by infinity.

Three discarded trials appear as `experiment` in the raw table.
Bypassing the executor for synchronous simplex calls saved 0.41%
at the median over 30 pairs and duplicated solve dispatch. Changing
the selection of tied branches to a single maximum improved 10 costs
but weakened 20 bounds in 35 pairs. Counting free binary literals
instead of tracking their positions cost 0.16% more time at the
median of 25 pairs. None of these alternatives was retained.

## Recovering the two higher costs

The relaxation-induced neighborhood search (RINS) fixes integer
columns where the current LP and the incumbent agree. It usually
doubles the interval between searches after a failed attempt. At
`3e0bdc7`, a restriction solved optimally in presolve with zero
nodes keeps its current interval. A missed search that uses the
tree or runs out of budget still waits twice as long.

On `markshare2` this lowered the cost from 38 to **25** in all
five pairs at 78,700 nodes and in five more at one second. The
first five took 6.5% longer at the median. In the second five the
solver processed 6% fewer nodes. All 25 fixed-work bounds and the
20 control costs held. Median paired time rose 0.37% across the 25.

At `52a7ce7` both rounding heuristics share a work limit and a
maximum of eight binary choices. When a point is already feasible
and more than eight binaries are fractional, the solver lets the
tree improve the point. It can still flip a subset to find a first
point. This restored the previous full-budget result on `mas74`.

| Input | Nodes | Median cost before → after | Median bound before → after |
| --- | ---: | ---: | ---: |
| `mas74` | 29,184 | 11,978.80 → **11,801.19** | 10,870.85 → **10,873.05** |
| `mas74` | 14,592 | 12,101.89 → **11,801.19** | 10,799.58 → 10,788.06 |
| `mas76` reversed | 32,134 | 40,005.05 → 40,005.05 | 39,329.74 → 39,329.45 |
| `mas76` reversed | 16,067 | 40,005.05 → 40,005.05 | 39,242.48 → 39,242.25 |

The [`flips` rows](results/repair/steps.tsv) include both caps for
`mas74`, `mas76` and `markshare2`, each in original order, reversed
and shuffled with seed 475831. In 90 pairs, ten costs improved and
80 tied. Bounds improved in 15, tied in 60 and weakened in 15.
The gap fell in 20 and grew in ten, all on reversed `mas76`.
Time fell 0.32% at the median. These are development cases.

### Rechecking both orders and the shuffle

The [new comparison](results/repair/packing-orders.tsv) pairs
`1c9a633` with `5687162` at the same two node limits on `mas74`
and `mas76`. Both builds returned the same cost in **all 60 pairs**.
At 29,184 nodes on shuffled `mas74`, the bound rose from 10,851.319
to 10,851.356 in all five pairs. The other 55 bounds and gaps tied.
The largest point violation was 1.48e-10 or less.

On reversed `mas76`, `1c9a633` already returned 39,329.45 and
39,242.25. The small losses above are relative to the intermediate
build `3e0bdc7`. Both the half and full caps took less time on
`5687162` in every pair, with median paired changes of −5.53%
and −5.49% respectively.

Repeat the [fixed limit comparison](#repeating-a-fixed-cap)
with `--names mas74 mas76` at the full cap and with `--half`.
Run each once in the original order, once with `--order reverse`
and once with `--order 475831`. Each command runs five rounds.

## Ordered assignments

For an assignment with an order variable for each job, selecting a
transition can require the next job's position to increase strictly.
The resulting assignment can only contain a cycle through the dummy
start and end. Every feasible solution then visits all jobs in one
sequence. Presolve minimizes the cost of each subset by its last job.
It reads the unit equalities and the order inequalities from the
matrix. Missing transitions are allowed. The table covers at most
16 jobs and uses at most 8 MiB.

The costs and offset must be integers small enough to add exactly.
The best sequence supplies a bound even if the input has additional
constraints. The solver reports an optimum only if the lifted point
attains that bound and passes the original constraints. Otherwise
it continues with ordinary MILP search.

Changing how the solver rounded an intermediate bound had raised
the cost on `neos-5140963-mincio` from 14,410 to 14,412 at 21,050
nodes. Keeping fractional probe bounds restored 14,410 in one trial
but raised the cost on two other layouts. We rejected that change.

The [ordered assignment comparison](results/repair/mincio.tsv)
uses five pairs per layout at that cap and five original-order pairs
at one second. The new presolve found **14,393** with an equal bound
and zero point violation on all 30 calls. The previous build proved
none. At the node cap on the original input, median solver time fell
from 700 ms to 0.308 ms. The latter is solver time inside the CLI
and excludes process launch, input and external verification.

### Enumeration controls

The [generated comparison](results/repair/ordered.tsv) uses 20 cases
per row, each with four to eight jobs, signed prices and three orders.
Each order has five alternating pairs with a one-node limit and a
one-second ceiling. Build 0 is `52a7ce7` and build 1 adds the ordered
assignment presolve in `49fff7a`. The checker enumerates every job permutation and
checks the exported points against the original input.

| Family | Optimal before | Optimal after | Median solve before → after |
| --- | ---: | ---: | ---: |
| All transitions | 150/300 | 300/300 | 762 → 37 µs |
| Missing transitions | 180/300 | 300/300 | 640 → 37 µs |
| Separate cycle allowed | 195/300 | 195/300 | 616 → 631 µs |

For the last family, two order inequalities allow a pair of jobs
to form a cheaper cycle of their own. The checker also enumerates
all permutations of the remaining jobs. The presolve declined all
300 cases. Every cost and bound matched the previous build.
All 1,800 calls returned checked points. All 480 unfinished calls
reached the node limit.

```sh
for family in dense sparse split
do
  mise exec -- uv run --no-project scripts/check_ordered_assignments.py \
    "$before" "$after" --suite "$family" --seed 753900 --count 20 \
    --orders original reverse 113793 --rounds 5 --nodes 1
done
```

Repeat the fixed-cap command below with `--names neos-5140963-mincio`
and each order in `reverse 475831 901071 901072`, plus one run without
`--order`.

## Repeating a fixed cap

Build the CLI from each revision with
`mise exec -- cargo build --locked --release -p jkopt --features direct,threads --bin jkopt`.
Save each binary separately. The test uses the same archived inputs
as the [compact comparison](hillclimb.md#repeating-the-compact-comparison).

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --seconds 3 --names markshare2 mas74 mas76 aligninq misc07
```

Omit `--names` to cover all 36 shared timeouts. Add `--half` for half
the original cap or `--order reverse` to reverse both axes. An integer
such as `--order 475831` shuffles both axes without editing the decimal
coefficients. The CLI reports both the requested and actual node counts.

## Reusing model and branch bounds

A cloned problem now shares its cone list, objective, constraint matrix
and bounds. Changing a bound detaches it from the original problem.
Later variable updates can use the same allocation. A sibling in the
search tree still gets its own bounds and propagates only on that copy.
The simplex search recycles the previous LP's two vectors once it has
installed their replacements.

The [fixed-node trials](results/repair/bounds.tsv) use the caps above
on `aligninq`, `gen-ip054`, `graphdraw-domain`, `markshare2`, `mas74`,
`misc07` and `qnet1`. Each row has five alternating pairs per model.
All 210 calls reached the node cap and passed the point check. Costs,
bounds and gaps matched in every pair. The largest violation was
4.09e-11.

| Change | Revision | Median paired solver time change |
| --- | --- | ---: |
| Allocate a new shared object for each update | Discarded | +0.27% |
| Replace detached bounds in place | `929eb6b` | −0.15% |
| Refill the previous LP's two vectors | `99a1381` | +0.10% |

The first two rows compare with `a73ea7f`. The third compares with
`929eb6b`. These small timing differences give no reliable speedup.
[Process instruction counts](results/repair/bounds-instructions.tsv)
include three further repeats per build with up to three concurrent
single-threaded calls. Replacing detached bounds added 0.08% to 0.18%
on the seven controls. Recycling lowered the median count on six,
by up to 0.50% on `markshare2`. On `aligninq` it rose by less than
0.01%. Keeping variable bounds local saved less memory on the cone
models and still raised the instruction count on six integer controls.

For an independent check, we enumerated 48 small mixed models. All
one-node points attained their known minima, 16 with a matching
bound. Every model closed within 2,500 nodes. The total stayed at
547 nodes over the 48 full solves in all five rounds.

## Cone solver memory

The [memory trials](results/repair/cone-steps.tsv) pair five inputs
in alternating order for five rounds. Each comparison has 25 pairs.
These are process peaks in decimal MB from `/usr/bin/time -l`,
including parsing. They include the input text throughout each solve.
The earlier [half-second comparison](hillclimb.md#final-half-second-cone-comparison)
found a peak of 578.4 MB across 41 models, up from 497.2 MB.

On the five inputs here, automatic selection at half a second used
**601.6 MB before and 540.5 MB after** the storage changes. These
are the `storage-auto` rows for `e0a0a96` and `c3cd1a8`. The median
difference across pairs was −54.33 MB. Both builds reported five
optima on the shear wall and timed out on the other 20 calls.
This comparison uses solver-reported errors to screen changes.
It does not establish feasibility of the timed-out points.

| Model | Median peak before | Median peak after |
| --- | ---: | ---: |
| `db-plate-yield-line-fox` | 601.5 MB | 540.4 MB |
| `joint_FC_7` | 590.5 MB | 536.2 MB |
| `db-plate-yield-line` | 488.3 MB | 433.3 MB |
| `qssp180` | 397.8 MB | 372.2 MB |
| `db-shear-wall` | 56.1 MB | 54.0 MB |

### Separating setup from solver progress

A faster setup can leave time for another step, increasing peak
memory when that step allocates a workspace. To measure that effect
we also capped PDHG at zero or 32 steps on the same inputs.
The zero-step run used a one-microsecond solve limit after setup.
The 32-step run used a five-second ceiling. Every call reached its
intended step count. The time column is the median paired change in
setup plus solve time. Each row uses its own baseline.

| Change | Check | Median paired peak change | Median paired time change |
| --- | --- | ---: | ---: |
| Move scaled matrices into the CPU engine, `aa4da0b` | Setup | −16.20 MB | −0.30% |
| Defer transpose until point recovery, `6dd5f53` | Automatic, 0.5 s | −3.44 MB | +0.04% |
| Release the projected model before factorization, `dbd5fd0` | Automatic, 0.5 s | −1.93 MB | +0.06% |
| Share cone offsets across sessions, `a73ea7f` | 32 steps | −4.21 MB | +0.97% |
| Share model vectors, `929eb6b` | 32 steps | −16.02 MB | −0.73% |
| Use one restart layout for three CPU engines, `b5bb706` | 32 steps | −0.38 MB | −0.87% |
| Reuse row activities for scaled cone offsets, `c3cd1a8` | 32 steps | −4.11 MB | −0.04% |
| Reserve space for the exact number of row activities, `c41f7d5` | 32 steps | −2.15 MB | +0.01% |
| Pack triplets while validating them, `d50ad51` | 32 steps | −23.63 MB | +0.15% |
| Reuse the transpose from norm estimation, `ea0c78f` | 32 steps | +0.07 MB | −0.59% |
| Reuse points for shifted bounds, `7e54b52` | 32 steps | −13.40 MB | −0.01% |

We also compared [90 full exports](results/repair/cone-exports.tsv)
across the last nine revisions in the table. All nine exported the
same primal and dual vectors after 32 steps for each combination
of model and precision. Each digest covers the `--point` file after
its timing line. These checks cover both `f32` and `f64` iterations.
The timing data above use `f64`.

The triplet change lets the Rust iterator reuse an owned input
allocation for packed indices. In the 32-step runs it saved 2.75
to 28.02 MB per model at the median. It also reduced peak memory
in the separate half-second `compact-auto` runs from 552.6 to
521.9 MB. Both builds passed only the shear wall. On
`db-plate-yield-line-fox` the median worst error increased from
0.999 to 72.3 as the deadline caught different steps of the fallback.

Removing the transpose entirely saved 7.47 MB at the median of
the 32-step pairs. Instruction counts rose on all five inputs.
Applying the same idea in power iteration added instructions during
setup and gave little memory back. Both experiments were discarded.
Several timed runs overlapped with unrelated CPU work. The
`scatterstep-auto` pair, for example, passed the shear wall only
twice per build. All these observations remain in the table.

Build each `cblib` release harness with `--features direct,threads`.
For the fixed-work trials we set `Settings::iteration_limit` to 32
in an otherwise identical harness. Pass each serialized input from
`scripts/compare_cblib.py` to the harness with `--method pdhg`,
`--time-limit 5`, `--tolerance 1e-6`, `--device cpu` and
`--precision f64`. Repeat with `--point` and both precisions for
the export checks. Use `--method auto --time-limit .5` with the
original iteration limit to repeat the five-model timed comparison.

Each restart now moves the last checked iterate into the center.
The previous center and the buffer for the next displacement can
temporarily hold shifted lower and upper bounds. The solver restores
the candidate before the next step so an interrupted solve can
still report the last point. On the fixed run the largest peak fell
from 403.3 to 382.9 MB. The median time change was less than 0.02%.

Streaming endpoint norms in `norms` and `endpoints` also saved
memory, but increased instruction counts on seven integer controls.
Reusing a quadratic workspace (`scratch`) saved less than reusing
the displacement. Dropping the fallback engine before returning
the retained iterate (`dropengine`) left the peak unchanged.

The `buffers` and `recenter` rows test two equivalent ways of writing
the shifted bounds. Both preceded the change to equality pricing.
On the final `reused-auto` run, after pricing changed, median paired
peak RSS fell 5.21 MB. The largest peak rose from 474.4 to 493.2 MB
as the Fox plate reached a later step. The two builds solved the
shear wall five times each. All other calls timed out.

### Building the projected rows

The scalar and expanded substitution paths now share a compensated
row builder. It sorts and combines substituted coefficients in one
row at a time. This removes a second implementation that held and
sorted all the triplets at once.

The [isolated comparison](results/repair/cone-assembly.tsv) stopped
after projection in `ea0c78f` (`fullbatch`) and `eae0085` (`rowsbatch`).
Elapsed time covers only projection. Process counters include input
parsing. All five pairs per model matched in dimensions,
nonzeros and sum of coefficients. These checks are a screen for
changes in the reduced matrix. The full solves below also check
points in original coordinates.

| Model | Median projection time | Median peak RSS |
| --- | ---: | ---: |
| `db-plate-yield-line` | 13.59 → 10.06 ms | 192.9 → 173.2 MB |
| `db-plate-yield-line-fox` | 27.50 → 12.06 ms | 228.9 → 203.0 MB |

The half-second runs in `merge-auto` reached different stages of
fallback. The maximum over five models fell from 510.1 to 509.1 MB
while the median on the regular plate rose by 12 MB.

### Spending the remaining time on equality prices

At a feasible origin with zero gap, homogeneous equality prices
can reduce the dual error while leaving the primal point unchanged.
In `62888d9`, conjugate gradients can use a second batch if the
preconditioned residual fell during the first and remains above
its relative target. Pricing shares the Newton trial cutoff at
three quarters of the wall budget. It can use at most half of
the iteration budget. The original model still determines whether
the price is an improvement and whether it meets tolerance.

[Five alternating pairs](results/repair/cone-prices.tsv) on each
of the five `joint_FC` models below compared `eae0085` with
`62888d9` at half a second and 1e-6. All 50 calls timed out with
zero primal error and zero gap. All 25 dual errors fell. The
median went from 0.018202 to 0.015222. Peak process memory fell
from 504.7 to 417.2 MB and median elapsed time from 514.4 to
502.0 ms. Both builds passed 20 of 30 [generated controls](results/repair/cone-chains.tsv)
at 1e-8. Each pair had identical worst errors. The two cases with
mixed free columns timed out in all five rounds.

With `7e54b52` as the second build, repeat the first command below
at 15 seconds and one round. Both builds passed all five in 5.03
to 5.64 s. Three additional pairs on `joint_FC_5` at 7.5 seconds
passed in all six calls. Every pair matched in iteration count and
worst error. The median time on these three pairs went from 5.219 to
5.240 s. These longer calls still use the full projected factor.
Their peak resident memory was about 531 MB on either build.

Run the `cblib` release harnesses with `direct,threads` using one CPU
thread. Here `before` is `eae0085` and `after` is `62888d9`.

```sh
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$before" "$after" --time-limit .5 \
  --tolerance 1e-6 --rounds 5 --counters \
  --only joint_FC_5 joint_FC_7 joint_FC_8 joint_FC_9 joint_FC_12
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$before" "$after" --chains --rounds 5 --time-limit .5 \
  --tolerance 1e-8 --counters
```

## Starting phase one with smaller row errors

A zero-cost simplex probe looks for a certificate of infeasibility.
On a bounded model with more rows than columns it can start each
column at the endpoint nearest zero, or at the endpoint nearest the
current homogeneous self-dual (HSD) point. The latter helped both
[pipe models](hsd-exact.md#choosing-a-starting-bound-in-phase-one)
but added 668 steps on `neos-950242_if`.

In `c73546a` the probe compares the sum of squared row violations in
the scaled simplex coordinates. The start near the HSD point must
improve this sum. On `neos-950242_if` it raised the sum from 256 to
281. On `piperout-d20_if` it cut the sum from 468,411 to 37,909.
Both starts keep the zero objective and the same proof checks on
the original model.

[Five alternating pairs](results/repair/phase-one.tsv) per model gave
the same step counts in every round. All 30 certificates passed
independent fraction replay. The columns give medians.

| Model | Steps before → after | Seconds before → after | Billion instructions before → after |
| --- | ---: | ---: | ---: |
| `neos-950242_if` | 5,730 → 5,062 | 0.840 → 0.642 | 18.396 → 14.474 |
| `piperout-d20_if` | 6,501 → 6,501 | 0.479 → 0.479 | 11.450 → 11.453 |
| `piperout-d27_if` | 7,491 → 7,491 | 0.482 → 0.484 | 11.768 → 11.772 |

At three seconds, each build supplied 114 checked proofs across
127 archive models. The same 111 agreed with the archive labels.
On these 111 calls the step total fell from 653,166 to 652,401.
In addition to the 668 steps above, `neos-578379_if` saved 46 and
`physiciansched5-3_if` saved 51. Every other count tied.
The three [decimal input disagreements](hsd-exact.md#decimal-unboundedness)
remain. The binary64 proofs establish infeasibility and the exact
decimal witnesses establish unboundedness on `atlanta-ip_ub`,
`dws012-02_ub` and `dws008-03_ub`.
Each of the 13 timeouts supplied an independently checked proof
on a separate 30-second retry with the new build. The longest took
23.57 s on `genus-sym-g62-2_if`. Overall, 124 of 127 proofs agree
with the archive.

Both builds proved all 72 generated conflicts and 29 Netlib conflicts.
The [feasible controls](results/repair/phase-one-controls.tsv) covered
60 generated LPs and 77 Netlib LPs at 1e-4 and 1e-8. Both verified
273 of 274 calls. Every exported point digest matched across the pair,
including the sole timeout on `woodw` at 1e-8.
In three more pairs at a 12-second limit, all six `woodw` calls
verified after 71,948 steps.

Use the `trace` release harness with `direct,threads` at `d50ad51`
(build 0) and `c73546a` (build 1). The `first` and `more` rows use
the [focused replay commands](hsd-exact.md#choosing-a-starting-bound-in-phase-one)
with five rounds. For the archive, remove `--only` and `--rounds`.
Run each archive again at 30 seconds with only the new binary and
`--only` the missing proofs. This single worker is indexed 0 in
the retry rows. For controls, keep `--instructions`, include
`--point-digest` on the feasible runs and use all three generated
panels plus Netlib. The latter uses `--netlib` on conflicts and
`--panel netlib` on feasible LPs.
The `netlib-wood` rows also use `--only woodw --tolerance 1e-8
--seconds 12 --rounds 3`.

## Keeping a checked point on large projections

On a short deadline the projected Newton trial could end before
it saved a point. The first few PDHG steps in the remaining time
could have large row and cone violations. Moving the usual cutoff
for the Newton trial from half to three quarters
of the wall budget lets it use a factor it has already built. The
change in `c11c2b0` applies only when substitution brings an oversized
model within the factor limit and the origin is unavailable for
equality pricing. The iteration reserve and acceptance tests are
unchanged.

The [independent checks](results/repair/cone-recovery.tsv) compare
`7e54b52` with `c11c2b0`. The numbers are medians of the largest
original-model error among linear feasibility, cone feasibility,
dual residual and gap. The half-second experiment had five alternating
pairs per model, the other short experiments had three. All 44 short
plate calls timed out. The new build reduced the largest error in 18
pairs and tied in four.

| Limit | `db-plate-yield-line` | `db-plate-yield-line-fox` |
| --- | ---: | ---: |
| 0.25 s | 0.99918 → 0.99866 | 0.99881 → 0.99881 |
| 0.50 s | 3.058 → 0.85684 | 0.99887 → 0.94581 |
| 0.75 s | 13.063 → 0.40520 | 72.296 → 0.59358 |

At half a second both new median linear errors were below 2e-10
and the cone errors were zero. The remaining error in each case
was the gap. Over all seven models, peak memory fell from 493.0 to
425.2 MB. The regular plate took 5.9 ms longer at the median and
used 30 MB more at the 0.25 s limit. Among the five other models,
only `db-shear-wall` verified. Both builds passed all five rounds
on it. The five other median errors tied. On `joint_FC_7` one pair
improved and one worsened.

At 12 seconds, both builds passed both plates with matching residuals
in 36 and 62 iterations. Each took about 3.12 and 3.73 seconds,
respectively. The longer solves still used the projected factor.

### Alternatives checked on the same inputs

In the `origin` experiment, PDHG could return its starting point
when it improved the largest error and no individual error exceeded
that of the last PDHG step. Automatic selection then preferred that
point to a nearly feasible Newton point on the Fox plate. The largest
error fell from 0.99887 to 0.99881 but the linear error grew from
9.08e-9 to 0.999 in four pairs. We dropped this change.

[Three screening trials](results/repair/cone-projection.tsv) use
the solver's reported errors. Requiring projected setup to consume
a quarter of the deadline (`longsetup`) helped the Fox plate alone.
Extending only until the first original-model check (`checkfirst`) helped
the regular plate alone. Allowing further steps (`checkfactor`)
helped both. The independent checks above use this last rule.

Run the paired `compare_cblib.py` command in the [pricing study](#spending-the-remaining-time-on-equality-prices)
with `--only db-plate-yield-line db-plate-yield-line-fox` at the
limits above. At half a second add `db-plane-strain-prism joint_FC_7
qssp180 nql180 db-shear-wall` to the list. At 12 seconds use one round.

## Checking early grid steps

A single factorization sometimes consumed a third of the limit. Waiting
four more steps to check a candidate left `qssp180` with a poor point
on timeout. In `6cc7d07` the interval starts at one, two or three steps
when that first check happens early. It reaches four by the fourth step.

In [five pairs](results/repair/cone-grids.tsv) against `c11c2b0` at
0.4 s this reduced the largest error on `qssp180` from 0.11407 to
0.05971 every time. The cone error halved, while the gap rose from
0.05644 to 0.05971. At 0.5 s all four grid medians matched. One
`nql180` gap rose from 0.22098 to 0.22258. Peak memory over the
four grids rose from 345.3 to 360.8 MB. Both 90 grids passed and
both 180 grids timed out in every round.

On independent loads with at least 2²⁰ factor entries, `3104eb2`
doubles the threshold for advancing after a full centering step.
The smoothing rate and original-model acceptance test stay the same.
These medians compare `6cc7d07` and `3104eb2`. Instruction changes
are medians of paired ratios.

| Model | Tolerance | Pairs | Steps | Seconds | Instructions | Largest error after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `qssp90` | 1e-6 | 5 | 17 → 15 | 0.2295 → 0.1986 | −12.03% | 2.501e-9 |
| `qssp180` | 1e-6 | 5 | 18 → 17 | 1.4552 → 1.3614 | −6.00% | 2.485e-9 |
| `qssp90` | 1e-8 | 3 | 17 → 15 | 0.2252 → 0.1946 | −12.13% | 2.501e-9 |
| `qssp180` | 1e-8 | 3 | 18 → 17 | 1.4362 → 1.3377 | −6.03% | 2.485e-9 |

All 16 pairs verified. The largest errors rose by less than 4e-15.
Both builds also verified all eight grids at 1e-8 with a 35 s limit
and all [25 transformed inputs](results/repair/cone-grid-controls.tsv).
The half-second outcomes held.

We tried a 0.4 threshold (`advance`). It saved five steps on `qssp90`
at 1e-6 but increased the gap a hundredfold to 2.501e-7. Using 0.4
with a 0.05 smoothing rate (`stepsize`) cut both gaps below 3.2e-11
but raised `qssp180` instructions by 0.56%. The retained threshold
of 0.2 saved work on both grids.

Run the paired `compare_cblib.py` command in the [pricing study](#spending-the-remaining-time-on-equality-prices)
with `--only qssp90 qssp180`, five rounds at 5 s for 1e-6 and three
at 10 s for 1e-8. At 0.5 s add `nql90 nql180` and use five rounds at
1e-6. The [control commands](plates.md) check the points after undoing
each change of units.

## Retrying an unfinished generator schedule

The seven-hour projection ran out of queue space on `100_0_2_w` after
46,611 branches. It had a valid bound and no schedule. Applying the same
repair to partially assigned schedules did not lower the cost. Always
projecting five hours helped this case but lost 1,413.71 on `100_0_4_w`.

In `d7d3057` each projection gets a third of the remaining nodes. If
the first one misses its target and returns no proposal, the solver tries
five hours. Both bounds cover all schedules, so it can keep the higher
one. The proposed switches can still leave hours uncovered. Only a
schedule checked against the full input can replace the incumbent.

The [paired calls](results/repair/commitment-retry.tsv) use `3104eb2`
as the control. These are medians of five rounds on `100_0_2_w` with
the same limit of 100,000 nodes and 1e-6 tolerance.

| Ceiling | Nodes | Seconds | Cost | Lower bound | Open cost |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 s | 100,000 → 97,364 | 0.771 → 0.902 | 16,093,374.75 → 16,092,396.20 | 16,089,848.23 → 16,089,960.85 | 3,526.52 → 2,435.35 |
| 5 s | 100,000 → 100,000 | 0.772 → 0.847 | 16,093,374.75 → 16,092,396.20 | 16,089,848.23 → 16,089,975.53 | 3,526.52 → 2,420.67 |

All ten pairs improved both cost and bound. The median paired time
at fixed work rose 9.66%. At one second all five new calls timed out
during the search. Both builds returned feasible points within the
deadline on all ten inputs, closed 40 of 50 numerical gaps and passed
15 strict reference checks. The other nine costs and bounds matched.
At 50 ms and separately at two nodes each build returned 50 feasible
points on time and closed no gaps.

We also tried packing the balance tables into one row per offer plus
a shared base (`packed`). This fit 7,280 offers under the 8 MiB data
limit. On `100_0_2_w` the extra price checks gained just 0.0155 on
the bound and took 7.12% more instructions. We dropped the change.

Use the [paired scheduling command](hillclimb.md#final-one-second-mixed-integer-cone-comparison)
with the ten `_w` inputs. Run `normal` at 1 s, `short` at 0.05 s
and `two` at 1 s with `--node-limit 2`. The `pilot` runs one round
at 6 s. The `gaps` series runs five at 5 s on `100_0_2_w` and
`100_0_4_w`. All except `two` use `--node-limit 100000`.

## Reusing hourly capacity costs

An [instrumented pass](results/repair/commitment-lookups.tsv) on the ten
schedules at 100,000 nodes found 64,855,549 supply curve queries.
At the first peak 90.5% repeated the previous query against the same
curve. Across all hours it was 63.0%. The final hour was reached only
1,502,446 times. The probe counts estimate binary search depth using
the bit length of the curve size. Timing runs omit these counters.

The first change reuses the most recent hourly quote among siblings.
The cache key is the lower endpoint of the remaining demand. Each
child still pays its own spending and excess capacity charge, which
uses the upper endpoint. The second change subtracts the output of a
generator one peak at a time. Once the lower bound rules out an offer,
the remaining subtractions can be skipped.

[Five alternating rounds](results/repair/commitment-cost.tsv) per
change used a five-second ceiling and the same 100,000-node cap. Both
comparisons matched all 50 costs, bounds, residuals, statuses and node
counts. Each build closed 40 gaps, passed 15 reference checks and
stopped at the node limit ten times. The changes below are medians
of the ratios of the ten-model sums in each round.

| Change | Before | After | Median total seconds | Time | Instructions |
| --- | --- | --- | ---: | ---: | ---: |
| Reuse quotes | `d7d3057` | `6e4a124` | 5.387 → 5.264 | −2.30% | −0.97% |
| Stop at the first rejection | `6e4a124` | `46933bf` | 5.312 → 5.185 | −1.91% | −4.37% |

The total time fell in all ten rounds. Reusing quotes reduced the median
paired time on `100_0_2_w` by 6.02%. Stopping early saved 9.44% on
`50_0_4_w` and reduced instructions in all 50 pairs.

At one second, one `100_0_1_w` timeout after adding the cache reduced
numerical closures from 40 to 39 of 50. Both builds passed the strict
check on 15. Five more pairs on that model all closed at 38,087 nodes.
For the second change both builds closed 40 of 50 on time and kept
15 strict matches. Each timed out once and reached the node cap
nine times. Two bounds differed in round one, up 2.40 on `100_0_1_w`
and down 0.85 on `100_0_2_w`. The other 48 matched.

Use the [same commands](#retrying-an-unfinished-generator-schedule)
for `pilot` and `normal`. Run `fixed` on all ten inputs with the
5 s ceiling and `spot` on `100_0_1_w` and `100_0_2_w` at one second.

## Preserving short schedule searches

The [node sweep](results/repair/commitment-limits.tsv) caught a cost
of the retry that the 100,000-node test missed. On ten schedules at
10,000, 30,000, 50,000 and 75,000 nodes, splitting the remaining work
into thirds (`46933bf`) lost five costs and five bounds against
`3104eb2`. A proportional cutoff (`width`) lost four bounds at
10,000 nodes. A fixed allowance (`queuecap`) weakened the bound on
`100_0_2_w` at 35,000, 40,000, 45,000 and 50,000 nodes.

`52abf6c` keeps the first search intact below the queue capacity of
65,536. Above it, including at the cutoff, the first two attempts
can use up to 32,768 and 65,536 nodes in total, including the initial
pricing work. After a costly first attempt the complete search
uses seven peak hours. Every proposal still needs a feasible schedule
across all hours.

Of 120 pairs on ten schedules and twelve limits from 10,000 to
75,000 nodes, 118 tied on cost and bound. The other two improved both
on `100_0_2_w`, at 65,536 and 75,000 nodes. At 100,000 nodes the
[original order and three permutations](results/repair/commitment-orders.tsv)
gave the following values in all five rounds at five seconds.

| Input | Build | Cost | Lower bound | Difference |
| --- | --- | ---: | ---: | ---: |
| `100_0_2_w` | `3104eb2` | 16,093,374.75 | 16,089,848.23 | 3,526.52 |
| `100_0_2_w` | `52abf6c` | 16,092,396.20 | 16,090,077.02 | 2,319.18 |
| `100_0_4_w` | Both | 15,751,370.61 | 15,750,990.22 | 380.38 |

The first interval shrank by 34.24%. Its cost and bound also beat
all three [pre-sorting permutations](hillclimb.md#consistent-generator-order).
Both builds closed 40 of 50 original-order calls at each of one
and five seconds, with 15 strict passes. At five seconds the median
paired change in total time was −3.91% and instructions fell 4.32%.
At one second the same ten costs and bounds held for each build.

The two-node runs tied. At 50 ms all 50 pairs were feasible and on
time with equal bounds and equal median costs per model, but three
individual costs rose. In the largest miss, `100_0_1_w` stopped at
206 nodes instead of 211 and cost 1,145,302 more. Replaying all ten
models at each of the six observed node counts matched all 60 costs
and bounds between builds. Fixed limits can change how the solver
allocates work, so this check does not rule out losses at a deadline.

Use the [paired commands](#retrying-an-unfinished-generator-schedule).
The `depthN` series uses one round, `--node-limit N` and a six-second
ceiling. Run `fixed` for all ten schedules at five seconds. For `gaps`
use the two open schedules with `--column-order reverse`, `317601` and
`317602` in separate runs.

## One inventory update for all CPU widths

The [earlier validation](hillclimb.md#inventory-proofs-before-branching)
found 349 slower narrow controls in 360 pairs. We repeated that test
on the same seeds using the old release binaries. The size of the
penalty varied. Median solve times were 17.00 µs on `9461094`,
16.29 µs on `4d1c61c` and 19.77 µs on `52abf6c`. The middle build
was faster in this repeat. We used the last build as the immediate
baseline for the new change.

On the CPU, `3b7da4b` uses the [moving minimum](lots.md#path-solver-limits)
at every width. For each stage it stops at the smaller of the storage
limit and the most stock available after meeting demand. All earlier
stock levels enter the queue at most once. A scratch row holds their
indices. This removes a separate quadratic loop, a temporary array
for opening inventory and an allocation for the queue.

[Five paired rounds](results/repair/lot-pairs.tsv) used 24 seeds per
family in three orders at each of two caps. All 5,760 CLI calls proved
the independently enumerated cost before branching. The exported
points had zero violation. Each cell below shows the median solver
time in a new process. Parsing and process startup are outside that
timer. The percentage is the median paired change at 100,000 nodes.

| Inventory | One node, µs | 100,000 nodes, µs | Paired change | Faster pairs at 100,000 |
| --- | ---: | ---: | ---: | ---: |
| Narrow | 17.96 → 15.25 | 18.00 → 15.13 | −17.99% | 340/360 |
| Wide | 29.29 → 22.52 | 29.23 → 21.98 | −24.61% | 354/360 |
| Cumulative | 23.46 → 19.83 | 23.04 → 19.67 | −14.82% | 344/360 |
| Cumulative and wide | 34.58 → 26.77 | 34.81 → 26.96 | −22.71% | 354/360 |

To separate startup effects from repeated calls, we parsed each
model once, called `solve_milp` three times to warm up, then timed
250 calls with fresh settings at one node, 1 s and `1e-8`. Each
call checked optimality, exact cost, bound and zero violation. Five
rounds alternated the order of the two executables. Median paired
time fell 12.17%, 31.23%, 10.56% and 30.77% in table order. At
storage limit seven on narrow models it rose 0.11%. An earlier
trial (`lotlinear`, 200 calls per group) simply applied the existing
wide routine everywhere. It slowed the narrow cases by 8.40%.

The file groups five rounds in order on each row. `solve_s` measures
one CLI solve in seconds. `ns` measures nanoseconds per in-process
call including assertions. The `measure` series compares `lot0`
(`9461094`), `lot2` (`4d1c61c`) and `lotbase` (`52abf6c`).
The `end` and `repeat-lotend` series compare `lotbase` and `lotend`
(`3b7da4b`). For the CLI series, run the following command using
the same single-threaded release builds as the compact MILP study.

```sh
for panel in narrow:619500 wide:619600 cumulative:619700 combined:619800; do
  mise exec -- uv run --no-project scripts/check_lot_flows.py "$before" "$after" \
    --suite "${panel%:*}" --seed "${panel#*:}" --count 24 \
    --orders original reverse 942311 --nodes 1 100000 --rounds 5
done
```

## Sharing the MILP search code

The release CLI contained three copies of the branch-and-bound search.
The main solver reports progress and the two nested searches discard
it. Passing the callback by reference (`155be14`) let the compiler
emit one copy for all three callers. On this Mac, `nm` showed three
`milp::search` bodies before and one after. File size fell from
9,164,112 bytes to 7,014,192, down 23.46%. This comparison used the
same release profile and features.

A [four-build rotation](results/repair/lot-release.tsv) put the
narrow control in context. In 360 cases at 100,000 nodes, medians
were 18.36 µs on `lot0`, 20.31 µs on `lotbase`, 16.79 µs on `lotend`
and 16.21 µs with the shared function (`monosolve`). The last build
beat the first in 343 pairs and `lotend` in 273. Every result was
exact. These are the same [narrow controls](#one-inventory-update-for-all-cpu-widths)
with all four executables in the listed order.

All 90 [four- to 128-period examples](results/repair/lot-horizons.tsv)
matched the original costs at one node. Five rounds rotated the last
three builds on the six [input hashes](lots.tsv). Against `lotbase`
the shared version won 29 of 30 comparisons. On the [300-period model](results/repair/lot-public-pairs.tsv)
all 100 calls proved 45,592 with zero violation. Using the
[earlier five orders](hillclimb.md#inventory-proofs-before-branching)
and one second per call, the moving minimum reduced paired median
time 12.89% across 25 pairs. Sharing the search added 1.51% in
another 25 pairs.

The [36 fixed node limits](results/repair/root-cuts.tsv) tell a
different part of the story. In `mono-shared`, median time fell on
33 models. The sum fell in all five rounds, by 0.51% at the median.
Costs matched in 179 of 180 pairs and bounds matched in 177. The
exceptions were two weaker bounds on `neos-3627168-kasai` and a
higher cost and weaker bound on `ran14x18-disj-8`. In all three
cases the shared version completed one fewer round of mixed-integer
rounding (MIR). Both builds spent up to a fifth of the three-second
limit on root work.

Keeping the same caps at 1, 4.5 and 6 s (`mono-focus`) gave eight
cost improvements and six losses across 30 pairs. Bounds improved
in 16 and weakened in four. The `mono-cuts` control used 128 nodes
and 30 s to let both builds finish the same 29 and 18 cut rounds.
All six costs and bounds matched. Paired median cut time rose
4.06% and 3.04% respectively.

## Rounding only the active coefficients

MIR subtracts the contribution of the chosen endpoints from the
right side before rounding. Fixed terms still count here. After the
translation their distance from the endpoint is zero. `27b1610`
remembers the column indices of the remaining terms, skipping zeros
and fixed terms in the integer division loop. It retains the exact
substitution of row activities.

We repeated `mono-cuts` as `mirsparse-cuts`. A second panel
(`mirsparse-test`) used the next twelve models ranked by median
time in MIR in `mono-shared`. All 42 pairs at 128 nodes and 30 s
matched on cut rounds, root and final bounds, cost, node count and
point violation. MIR time fell in 41 of 42 pairs. Median paired
changes in the sum of MIR times were −4.21% on the two models
and −5.31% on the twelve. Total solve time fell by 1.93% and 0.44%
respectively. The twelve-model total rose by 0.10% in one round.

The [raw results](results/repair/root-cuts.tsv) give both revisions
for every series. Use the [fixed-work replay](#repeating-a-fixed-cap)
for `mono-shared` and `mono-focus`, with the time limit in `limit_s`.
For the 128-node series, use the same command with the selected
model names and `--node-limit 128 --seconds 30 --rounds 3`.

## Reusing endpoint choices across divisors

Aggregated MIR scores several divisors against the same translated
integers. `afd9acd` computes each distance, signed coefficient and
right-side adjustment once. Flipping one endpoint updates just that
entry. These estimates only rank the alternatives. Deriving the
winning inequality still uses the original coefficient intervals.

Against `27b1610`, all 42 pairs at 128 nodes and 30 s again matched
on rounds, bounds, cost, node count and point violation. Each
percentage below is the median of three paired changes in total time
across the models in the row.

| Series | Models | MIR time | Solve time |
| --- | ---: | ---: | ---: |
| `mirshifts-cuts` | 2 | −21.97% | −9.77% |
| `mirshifts-test` | 12 | −3.50% | −0.02% |

The [measurements](results/repair/root-cuts.tsv) include an earlier
trial with the same arithmetic (`mirshift-cuts`). The final version
sped up MIR in 34 of 42 pairs. One twelve-model round took 0.33%
longer overall.

`mirshifts-focus` compares with `3b7da4b`, before sharing the search.
With caps of 753 and 1,292 nodes and deadlines of 1, 3, 4.5 and 6 s,
gaps narrowed in 27 pairs, widened in eight and tied in five. The
number of cut rounds still matters. At one second on
`ran14x18-disj-8`, eight rounds instead of six lifted the median
bound from 3,473.49 to 3,474.46 but raised cost from 4,213 to
4,342. At three seconds cost fell from 5,718 to 5,163 while the
bound slipped from 3,474.54 to 3,473.10.

## Reversing capacity inequalities

For nonnegative production `x`, switch `z` and capacity `M`, both
`x − Mz ≤ 0` and `Mz − x ≥ 0` enforce the same limit. The inventory
solver used to recognize only the first orientation. `817bff0` handles
either sign and declines a ranged row that imposes a second restriction.
The switch check is [shared with other reductions](../src/pdlp/milp.rs)
as of `4354eca`. All 432 paired transportation results matched across
that refactor.

We negated the coefficients of each `setup` row and changed its
sense from `L` to `G` in the [inventory generator](../scripts/check_lot_flows.py).
The `narrow` and `cumulative` cases used seeds 617900–617915, in
original order, reversed and shuffled with seed 871991. Three pairs
per case and order gave 288 calls per revision and cap.

| Node limit | Proofs before | Proofs after | Total nodes before | Total nodes after |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 288 | 288 | 0 |
| 500 | 288 | 288 | 4,893 | 0 |

All new calls matched the independent inventory optimum with zero
point violation. At 500 nodes the median paired time fell 97.83%.
The [measurements](results/repair/activation.tsv) identify the
reversed gates as `reversed`. Each row represents three rounds of a
build on one ordered input at one cap. A single value repeats in
each round. Comma-separated values are in round order.

## Choosing lanes for fixed-charge shipments

The first shipment on a lane pays a setup charge. `54fbc6d` estimates a
unit price by spreading that charge over the most the two endpoints
can trade. It tries the cheapest lanes first, then tries giving priority
to endpoints where losing the cheapest option costs the most. Each
start exchanges pairs of shipments around four-lane cycles, including
the cost of opening and closing lanes. A flow whose switch disappeared
in presolve starts at zero. The solver checks the full point against
the original rows and keeps a cheaper feasible shipment. This step
supplies no lower bound.

The [generator](../scripts/check_transport.py) enumerates integral
shipments. With the switches fixed, integral supply and demand give a
transportation problem with an integral optimum. The tests compare
18 ordered inputs against HiGHS. The three suites cover large setup
charges, relatively expensive freight and an additional blocked lane.

The [trial rows](results/repair/activation.tsv) include the alternatives
on seeds 316800–316823, using the original layout, its reverse and seed
435511. At one node, trying only the cheapest lanes reached the exact
cost in 133 of 216 calls. Prioritizing expensive alternatives reached
128. Trying both on the original model reached 137. None changed the
blocked cases until we also checked the smaller model after presolve.
On seeds 891300–891323 with shuffle seed 171051, that version reached
199 exact costs against 78 before. Both proved all 216 at 100,000 nodes.

We then compared `817bff0` with `54fbc6d` on a third set, rotating
the order of the two executables over three pairs per layout.

```sh
for suite in setup freight blocked
do
  mise exec -- uv run scripts/check_transport.py "$before" "$after" \
    --suite "$suite" --seed 728031 --count 24 --rounds 3 \
    --orders original reverse 544179 --nodes 1 100000
done
```

| Node limit | Costs at the optimum | Proofs | Total nodes | Paired median time change |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 288 → 540 | 15 → 18 | 648 → 648 | +3.02% |
| 100,000 | 648 → 648 | 648 → 648 | 12,447 → 11,310 | −2.18% |

At the first node, cost fell in 333 pairs and tied in 315. Bounds
matched in all 648. The sum of excess costs fell from 10,815 to
1,047. All first-node points had zero violation. The largest violation
at the higher limit was below 6 × 10⁻¹⁴. The `transport` rows in the
[same file](results/repair/activation.tsv) give the results by input.
Trial rows have one round each.

### The public shipping case

On `ran14x18-disj-8`, every new call returned cost 3,776. Point
violation stayed below 2.41 × 10⁻⁹. Every old cost and gap was
higher. The published cost is 3,712. Neither build proved the optimum.

| Budget | Median relative gap before | After | Bound wins / ties / losses |
| --- | ---: | ---: | ---: |
| 1 node, 1 s | 48.81% | 8.78% | 0 / 25 / 0 |
| 50 ms | 48.75% | 8.68% | 0 / 25 / 0 |
| 1 s | 13.25% | 7.95% | 24 / 0 / 1 |
| 1,292 nodes, 3 s | 12.07% | 7.72% | 25 / 0 / 0 |

At one second, median node count dropped from 1,577 to 1,093.
At equal node counts the new tree took 18.25% longer at the paired
median and solved 6.11% more tree LPs. These are improvements in
solution quality with a measurable cost per node.

The [public results](results/repair/shipment-public.tsv) include
the earlier `shipboth` and `shipclosed` pilots. The four `shipped`
series each use five pairs in the original order, reversed, and
shuffled with seeds 435511, 470194 and 470195. Use the
[fixed-cap command](#repeating-a-fixed-cap) with `--names ran14x18-disj-8`,
the listed seconds and `--node-limit` of 1, 1000000000, 1000000000
and 1292 respectively. Supply `--order` for each permutation.

## Cost bounds for disjoint groups

Once the integer variables are fixed, each priced continuous variable
may have its own interval and belong to at most one signed sum. Every
continuous coefficient must be +1 or −1. With integral endpoints, a
finite minimum has a completion on whole units. Two fractional terms
in a sum can move together while preserving it, choosing a direction
that does not increase cost. When one fractional term remains it can
move to an endpoint of its box or of the sum. The same argument works
after doubling half-unit endpoints. Overlapping sums, unpriced
continuous terms in a priced row and other denominators disable the
rule.

`fc64ab3` uses the resulting cost spacing to round the global bound
conservatively. The [first trial](results/repair/grouped-public.tsv)
also rounded the LP bounds used for ordering siblings. At 7,527 nodes
on `graphdraw-domain`, this weakened three of five bounds. Reversing
both axes raised the cost from 29,820 to 30,183. Keeping fractional
bounds for ordering preserved the original cost on all five
layouts at that cap.

The final `gridcost` comparison against `54fbc6d` used five pairs in
each of the original, reversed and three shuffled orders (485723,
101213 and 817263). All 100 costs matched. The first node gave the
same bound in 25 pairs. Both 3,763 and 7,527 nodes gave stronger
bounds in all 25 pairs each. At one second, 22 bounds improved and
three weakened. Each layout's median improved. In original order it
rose from 12,786.93 to 12,787.50. All calls still hit their limits.

The [enumerated models](results/repair/grouped-costs.tsv) use six
binary switches and three independent pairs of quantities. Each pair
has a sum or difference constraint. HiGHS independently matched all
144 combinations of model and order in the final series.

```sh
for suite in whole half
do
  mise exec -- uv run --no-project scripts/check_grouped_costs.py \
    "$before" "$after" --suite "$suite" --seed 291642 --count 24 \
    --rounds 3 --orders original reverse 103891 --nodes 1 500
done
```

At one node, 225 bounds improved and 207 tied. The sum of differences
between the enumerated optima and lower bounds fell from 734.753 to
657. Both builds proved 96 of 432 results. At 500 nodes each proved
432 of 432, spending 1,254 nodes in total. The `outer-cases` and
`near` trials used seeds 174010–174033, one pair and shuffle seed
321053. Both improved 51 bounds in 144 one-node comparisons. Adding
a rounding check near the incumbent saved no nodes, so we omitted it.

## First full replay after the fixes

We compared `1c9a633` and `c7983e0` on one M5 Pro CPU thread.
Five alternating pairs per model gave 410 strict passes before and
455 after. Every earlier pass survived in its own round. The extra
permutations below are separate. To check the counts, run
`mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair/first --fail-on-loss`.

| Panel | Limit | Before | After | Remaining failures per round |
| --- | ---: | ---: | ---: | --- |
| [Compact MILP](results/repair/first/mip-cumulative.tsv) | 1 s | 130/360 | 155/360 | 38 timeouts and 3 rejected answers |
| [Continuous cones](results/repair/first/cone-final.tsv) | 0.5 s | 150/205 | 155/205 | 10 timeouts |
| [Mixed-integer cones](results/repair/first/misocp-final.tsv) | 1 s | 130/235 | 145/235 | 2 node limits and 16 reference mismatches |

The [December 26 comparison](hillclimb.md#all-72-compact-integer-models)
had eleven weaker median MILP bounds. Nine now improved and two
tied (`csched010` and `qnet1`). Across all comparable medians, nine
costs improved and two worsened. Eighteen bounds improved and two
weakened. This identified three remaining cases to check.

| Model | Median cost before → after | Median bound before → after |
| --- | ---: | ---: |
| `neos-3627168-kasai` | 1,035,508 → 1,037,927 | 952,406 → 952,545 |
| `neos-4954672-berkel` | 3,311,158 → 3,326,404 | 1,756,660 → 1,741,550 |
| `csched007` | 398 → 398 | 290.54694 → 290.54614 |

At the [36 frozen node caps](results/repair/first/mip-nodes.tsv)
with a three-second ceiling, 30 costs improved and 150 tied. Bounds
improved in 46 pairs, tied in 130 and weakened in four. All four
losses came from `kasai`. The median round total fell from 29.053 to
28.347 seconds. Both builds reached the caps except for five early
proofs on `neos-5140963-mincio`. The [12 separate inputs](results/repair/first/orion-local.tsv)
retained 20/60 passes for each of three orders. On the shuffled layout
of `k16x240b` both the median bound and the median relative gap rose.
Those two medians can come from different rounds.

On the continuous panel, peak resident memory fell from 495.1 to
425.1 MB. The median sum of solver times fell from 7.118 to 6.601 s.
Of 50 paired timeouts the largest residual improved in 40, tied in five
and rose in five, all on `nql180`. Its cone error fell to zero but
the relative gap rose from 0.22098 to 0.22258. In a separate
[eight-model replay](results/repair/first/cone-memory.tsv) against
`e0a0a96`, the build with the higher memory peak, maximum memory fell
from 601.6 to 425.2 MB. No pair had a larger worst residual there.

All 235 mixed-integer cone results were feasible per build. Numerical
closures rose from 185 to 225. Of the latter, 80 missed the published
objective tolerance. Both `100_0_2_w` and `100_0_4_w` reached the
100,000-node cap. Median total solve time per round fell
from 11.169 to 7.225 s. All 200 pairs of power schedules, including
three extra orders, had cheaper points and stronger bounds.

## Cyclic inventories with shared suppliers

For a fixed choice of suppliers, the order in a period equals demand
plus the increase in stock. A positive order pays its own setup fee.
A supplier can serve many orders and charges its fee only once.

The solver first relaxes restrictions such as a joint capacity per
supplier. Within each cycle, fixing the order switches leaves a system
of stock differences. At a vertex, any sequence of periods without an
order touches a stock bound. This gives a short list of candidate
levels. A future limit can bind even if there is no order in that
period. Missing this case initially gave 58 instead of 57 in a
four-period example. All 4,096 comparisons with enumeration over every
stock level now agree.

For each possible initial stock, the solver finds the cheapest path
back to it. A running minimum prices all positive orders in one scan
of the sorted levels. It reuses that cost when the supplier choices
outside the cycle change. The search covers at most 16 shared fees,
128 periods per cycle and 2²⁴ entries across the tables it visits.
A quantity must scale to an integer by 2¹⁰ and a price by 2⁶⁰.
All path costs use exact signed 128-bit arithmetic.

The relaxation proves the original optimum only if its cheapest plan
satisfies every original restriction at the same cost. The solver
checks the physical limits exactly. Each accounting output appears
in just one equality and can round once on export. The solver checks
the whole point again at the tighter of the requested tolerance and
1e-8. A failed check, an unsupported coefficient or an interrupted
search leaves the problem to the ordinary solver.

We compared `c7983e0` with `c30398e`. The [public results](results/repair/cyclic-public.tsv)
cover `neos-3627168-kasai` in five layouts with five pairs each.
Both axes used the original order, reverse or seeds 193604, 193605 and
774428. Every new call proved 988,585.62 before branching. The largest
residual, 1.07e-11, came from the variable cost total. The earlier solver
reached the limit in all 50 calls. These are medians over each 25 pairs.

| Limits | Earlier cost | Earlier bound | Earlier gap | Earlier time | New time |
| --- | ---: | ---: | ---: | ---: | ---: |
| 753 nodes, 3 s | 1,013,327.20 | 954,979.75 | 5.75% | 1.399 s | 6.60 ms |
| 1 s | 1,048,317.99 | 952,544.69 | 9.08% | 1.000 s | 6.60 ms |

The [small models](results/repair/cyclic-inventory.tsv) have two cycles
and three suppliers. We enumerated all stock levels in half units and
checked all combinations of the two cycles. Three rounds and three
orders give 216 paired trials per family and limit. The direct and
billed cases encode the same schedules. The third family restricts
the orders allowed in two successive periods.

| One node | Optimal costs before → after | Proofs before → after |
| --- | ---: | ---: |
| Direct charges | 21 → 216 | 0 → 216 |
| A combined bill | 45 → 216 | 0 → 216 |
| Order limits | 51 → 156 | 0 → 144 |

All 648 pairs improved or tied on both cost and bound. The extra order
limits prevented 72 proofs at one node. At 500 nodes both builds proved
all 648 costs. Total nodes fell from 7,674 to 1,023. The median paired
time fell 95.75% on these small instances.

```sh
for suite in direct billed limited
do
  mise exec -- uv run --no-project scripts/check_cyclic_inventory.py \
    "$before" "$after" --suite "$suite" --seed 274597 --count 24 \
    --rounds 3 --orders original reverse 851146 --nodes 1 500
done
```

Use the [fixed cap command](#repeating-a-fixed-cap) with
`--names neos-3627168-kasai` for the first public comparison.
For the second, specify `--node-limit 1000000000 --seconds 1`.

## Cost bounds for flows and time differences

After fixing the integer variables, some schedules have constraints
on differences of start times. Some flow problems have the same
structure after transposition. If each row or each column has at
most one +1 and one −1, the continuous matrix is totally unimodular.
Single-variable rows can go into the box. If the remaining limits
are whole or half units, there is an optimal completion on that grid
whenever the optimum is finite. An unpriced intermediate event is
allowed. This argument rounds the global bound and leaves pricing
and branching inside the tree unchanged.

The [enumerated schedules](results/repair/lag-costs.tsv) compare
`c30398e` with `570d4bc`. After one node, 279 of 432 bounds improved
and 153 tied. The total shortfall from the exact costs fell from
1,153.29 to 1,048.50. Both builds returned 69 points and 60 proofs.
With a limit of 500 nodes each proved all 432 optima in 1,743 nodes.

In the [public comparison](results/repair/lag-public.tsv), both axes
used original order, reverse or seed 435216. At fixed node counts
all 45 costs matched and 30 bounds improved. These are medians
over five pairs in the original order.

| Model | Nodes | Cost | Earlier bound | New bound |
| --- | ---: | ---: | ---: | ---: |
| `csched007` | 920 | 407 | 290.2731 | 291 |
| `csched008` | 1,401 | 173 | 171 | 171 |
| `csched010` | 950 | 491 | 355.5237 | 356 |

At one second, 30 bounds improved and 15 tied. One cost fell, two
rose and 42 matched. The reversed `csched007` median cost rose from
398 to 399. Gaps narrowed in 28 pairs, widened in two and tied in
15. Every call reached its limit. The largest point violation across
the 90 pairs was 5.26e-13.

```sh
for suite in lags half-lags
do
  mise exec -- uv run --no-project scripts/check_grouped_costs.py \
    "$before" "$after" --suite "$suite" --seed 717801 --count 24 \
    --rounds 3 --orders original reverse 736251 --nodes 1 500
done
```

Use the [fixed cap command](#repeating-a-fixed-cap) with
`--names csched007 csched008 csched010` and each order above.
Add `--node-limit 1000000000 --seconds 1` for the timed runs.

## Unpriced choices and paid deliveries

A delivery problem can have two decisions for each order. A free
switch selects a route and a paid switch opens a lane. The original
slope scaling heuristic skipped the whole problem if any switch
was free. In `3fe6be6`, the private LP fixes the largest relaxed
entry in each unpriced packing row. Overlapping rows must agree
and cover all free switches. It then reweights the paid switches
and checks a completed plan with the original costs and constraints.
These choices never restrict the main search.

A pilot lost the optimum on seed 862196 at 16 nodes. Trying a new
route cost six LP calls and left an incumbent of 101. Local changes
found the exact cost of 100. We now leave that work to local search
when the estimated saving over the relaxation is smaller than the
mean fee. The [small schedules](results/repair/route-choices.tsv)
compare this version against `570d4bc`. On each schedule one supplier
can deliver to either or both customers per period. At fixed switch
values, the balance equations form a network with integral demands
and capacities. We can enumerate integer shipments to obtain the
optimum. HiGHS independently matched all 72 input and layout
combinations in the first sample.

Both builds agreed on all costs, bounds and node counts in 1,080
pairs. They proved 0, 340 and 360 of 360 cases at 1, 16 and 500 nodes
respectively. This includes three rounds with seeds 862190–862213
and one round on a second sample of 48 seeds.

The [public case](results/repair/route-public.tsv) is
`neos-4954672-berkel`. Each row gives medians over five pairs
in each of five layouts. Both axes used original order, reverse or
seeds 435511, 470194 and 470195.

| Limit | Earlier cost | New cost | Earlier bound | New bound | Earlier gap | New gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 772 nodes, 3 s | 3,326,404 | 3,092,851 | 1,715,857 | 1,730,230 | 48.37% | 44.51% |
| 1 s | 3,430,310 | 3,185,502 | 1,695,735 | 1,696,415 | 51.18% | 48.07% |

All 25 capped pairs improved on cost and bound. Median paired time
rose 1.72%. At one second 21 costs and gaps improved and four worsened.
Sixteen bounds improved and nine weakened. In original order the
one-second median cost rose from 3,326,404 to 3,453,156. No call
proved the optimum. The maximum point violation was 2.87e-11.

```sh
mise exec -- uv run --no-project scripts/check_backlogs.py \
  "$before" "$after" --suite exclusive --seed 862190 --count 24 \
  --rounds 3 --orders original reverse 744011 --nodes 1 16 500
mise exec -- uv run --no-project scripts/check_backlogs.py \
  "$before" "$after" --suite exclusive --seed 372804 --count 48 \
  --rounds 1 --orders original reverse 834217 --nodes 1 16 500
```

Repeat the [fixed cap command](#repeating-a-fixed-cap) with
`--names neos-4954672-berkel` for each layout. Add
`--node-limit 1000000000 --seconds 1` to test the deadline.

## Covering demand over several periods

Each balance says that deliveries plus the ending backlog cover
the new demand and the previous backlog. In an interval starting
at `s`, let `D(i)` denote cumulative demand through period `i`.
Replace a delivery in period `i` by `D(i) z` if switch `z` must
be on to make the delivery. Keep just the last such charge to a
shared switch. Sum these charges, the unreplaced deliveries and
the final backlog. The sum must cover demand over the interval.

To see why, take the last charged switch that is on. Its coefficient
covers all demand through that period. From there to the end every
replaced delivery is zero, so adding the remaining balances proves the
claim. If none are on, add all the balances. This also covers partial
shipments and customers served by several suppliers.

Revision `8b036a9` tests one balance and each adjacent pair after
generic rounding stalls. It keeps an idle delivery when using the
switch would add a larger term. Active deliveries use their switches.
A [pilot with four periods](results/repair/demand-long.tsv) and the smaller term on every delivery
cut the median gap to 33.96% at 772 nodes, but took 76.93% longer.
A single period saved LP iterations but made three of five fixed
costs higher. The two-period version reduced the extra time to 19.27%
with a median gap of 35.33%. We also dropped a switch elimination
that lost 61 first-node points on the small schedules.

On [`neos-4954672-berkel`](results/repair/demand-public.tsv) we used
the [same five layouts](#unpriced-choices-and-paid-deliveries) and five
alternating pairs per layout. The table compares both route pricing
and the demand cuts with `570d4bc`. Entries are separate medians.

| Limit | Earlier cost | New cost | Earlier bound | New bound | Earlier gap | New gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 772 nodes, 3 s | 3,326,404 | 3,085,978 | 1,715,857 | 1,978,596 | 48.37% | 35.33% |
| 1 s | 3,517,619 | 3,004,124 | 1,697,859 | 1,970,022 | 51.83% | 33.56% |

All 50 bounds and gaps improved. All 25 fixed costs and 24 of 25
timed costs fell. In original order at one second the cost fell
from 3,326,404 to 3,004,124 and the bound rose from 1,741,550 to
1,995,824. The catalog gives 2,612,710. No call closed the gap.
The largest point violation was 1.03e-10.

A [second comparison](results/repair/demand-cuts.tsv) starts at
`3fe6be6` to isolate the cuts. At 772 nodes 15 costs rose and ten
fell. Median paired time rose 15.70%. Under the one-second limit
23 costs fell and two rose. All 50 bounds and gaps improved. The
original-order median cost at one second fell from 3,453,156 to
3,004,124.

The [small controls](results/repair/demand-schedules.tsv) compare
`570d4bc` and `8b036a9`. Each period has one supplier, two shared
suppliers or two mutually exclusive routes. Dynamic programming and
HiGHS agreed on all 1,080 combinations of input and order. The first
sample used three paired rounds. The other two used one each.

| Seed range | Pairs per cap | Earlier proofs at 16 nodes | New proofs | Earlier nodes at 500 | New nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| 862190–862213 | 648 | 597 | 612 | 4,560 | 4,110 |
| 372804–372851 | 432 | 399 | 410 | 3,338 | 3,227 |
| 750643–750690 | 432 | 409 | 407 | 3,080 | 2,951 |

First-node costs and bounds agreed in all 1,512 pairs. Each build
found 946 feasible points and hit the exact cost 445 times. At
16 nodes, 55 bounds improved and ten weakened. Seven costs rose
and seven fell. There were 33 new proofs and nine lost proofs.
The final sample was added after selecting the cuts. It lost two
proofs overall, even though its total bound shortfall fell from
52.88 to 43.75. Both builds proved every case by 500 nodes. The
cumulative node count fell from 10,978 to 10,288.

Repeat the [public tests](#repeating-a-fixed-cap) with the model,
orders and time limits above. To reproduce the first sample, run

```sh
for suite in single shared exclusive; do
  mise exec -- uv run --no-project scripts/check_backlogs.py \
    "$before" "$after" --suite "$suite" --seed 862190 --count 24 \
    --rounds 3 --orders original reverse 744011 --nodes 1 16 500
done
```

For the second and third samples, set `--count 48 --rounds 1` and
use the first seed in each range. Replace `744011` with `834217`
and `274531` respectively.

## Scaling a partial load inside its disks

The [first replay](#first-full-replay-after-the-fixes) left `nql180`
with zero cone error and a worse gap. Its Newton trial stopped with
room inside every disk. The balance equations are homogeneous, and
the disk heads occur only in their cones and fixing equations. Scaling
the load, free coordinates and tails together preserves every balance.
Revision `0bacfaa` stops at the first tight disk or the estimated dual
objective. It changes only the exported trial point, before checking
the original residuals. The next Newton step is unchanged.

The [grid comparison](results/repair/cone-loads.tsv) uses `c7983e0`
as the control. With `--features direct,threads`, five pairs per
model at 0.5 s and 1e-6 gave these results on `nql180`.

| Trial | Median gap | Cone error | Tight iterations at 1e-8 |
| --- | ---: | ---: | ---: |
| Control | 0.22258 | 0 | 86 |
| Halve initial smoothing on all large factors (`linkedhalf`) | 0.12913 | 0.0005483 | 94 |
| Scale the saved load (`filldisk`) | 0.21559 | 0 | 86 |

All five new gaps improved on both the control and the original
0.22098 median at `1c9a633`. Both 180 grids still timed out. The
five `qssp180` pairs kept the same residuals. At 35 s and 1e-8, the
retained change matched all eight verified objectives, residuals and
iteration counts in one pair per grid. We dropped the smoothing change
because it increased cone error and required eight more iterations.

The [transformed cases](results/repair/cone-load-controls.tsv) use the
[plate commands](plates.md#replay) at tolerance 1e-8. At half a second,
two row scalings and two radius changes on each 180 grid gave 20
smaller gaps on `nql180` and 20 ties on `qssp180`. All 80 calls timed
out. We swapped the binaries in even rounds and restored the original
labels in the table.

The 17 smaller and eight large independent controls still passed on
both builds. Each build passed two of four new linked controls.
At a quarter of the radius both solvers claimed an optimum, but
the original-unit gap of 1.11e-8 missed tolerance. With row scales
from 2⁻²⁰ to 2²⁰ both timed out at 35 s. The returned gap rose
from 2.60e-5 to 2.65e-5 in that pair.

Use the [eight-grid command](plates.md#replay) with `--counters` and
the indicated binaries. For the shorter runs restrict it to `nql90
nql180 qssp90 qssp180` and set `--time-limit 0.5 --tolerance 1e-6
--rounds 5`.

## Reversed balances and the last allowed node

Multiplying a balance by −1 used to hide a [network cost bound](#cost-bounds-for-flows-and-time-differences).
Revision `558eb8f` records which rows need opposite signs to turn
each continuous column into a flow. It also checks the transposed
condition. It rejects conflicting signs. Tests cover 512 reflections,
transposes and deliberate conflicts, including a pair of rows that
can force a half-integral vertex.

Four searches still reported `NodeLimit` with a zero gap. On a
three-column example, the LP can earn 5 by scheduling 5/3 jobs.
Whole jobs and either overtime shift give a best cost on a grid
of 3 before adding the offset. A checked hint earns 3. Rounding
the global bound therefore proves the hint after one node. Revision
`d8aaa87` checks the entire frontier, including parked siblings,
before charging another node when this is possible. It leaves local
prices untouched for branch ordering. The test covers both senses.

The [paired results](results/repair/signed-balances.tsv) use the
[three delivery samples](#covering-demand-over-several-periods).
The control is `0bacfaa`. The middle bound uses `558eb8f`, with
identical costs, node counts, statuses and violations to the control.
The final columns use `d8aaa87`. Repeated results were identical within
each build. The table counts each row by its `rounds` field.

| Node limit | Stronger bounds | Weaker bounds | Proofs before → after | Total nodes before → after |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,278 | 0 | 0 → 0 | 1,512 → 1,512 |
| 16 | 64 | 0 | 1,429 → 1,433 | 8,421 → 7,973 |
| 500 | 0 | 0 | 1,512 → 1,512 | 10,288 → 9,784 |

All costs agreed to 1e-8. At 16 nodes the sum of the differences
between known optima and lower bounds fell from 277.26 to 250.
All four zero gaps now report `Optimal`. The separate 48 mixed
controls kept 16 first-node proofs and all 48 final proofs in
547 nodes over the panel.

## Checking linked disk loads in both units

Two [transformed grids](#scaling-a-partial-load-inside-its-disks)
exposed different failures. With row multipliers from 2⁻²⁰ to 2²⁰,
the regularization in the two diagonal blocks left too much error
in individual rows. More refinement solves did not clear it.
Revision `f0f27ff` reduced the diagonal shift from 1e-6 to 1e-7.
The transformed `nql180` passed in 2.43 s after the control reached
its 35 s limit. On the original grid the gap at 86 steps rose from
5.49e-9 to 5.67e-9. Both passed.

On disks with one quarter of the original radius, the absolute
term in the gap denominator made convergence easier. The solver
met its tolerance on that input but missed it after rescaling.
Revision `4b1aea9` also checks the gap in units of the largest
radius. For a radius `r` below one and the sum `s` of the absolute
primal and dual objectives, the multiplier is `(1 + s) / (r + s)`.
The original residual checks still apply. The test uses a single
linked disk of radius 1/64. Before the change its gap rose from
3.55e-9 to 1.42e-8 on conversion to a unit disk.

| `nql180` change | Before | Smaller shift | Both gap checks |
| --- | ---: | ---: | ---: |
| Rows up to 2⁸ | 5.49e-9 | 5.67e-9 | 5.67e-9 |
| Rows up to 2²⁰ | 2.54e-5, timeout | 5.67e-9 | 5.67e-9 |
| Radius × 0.25 | 1.11e-8, rejected | 1.13e-8, rejected | 5.67e-9 |
| Radius × 3 | 5.49e-9 | 5.67e-9 | 5.67e-9 |

The table shows the largest error after mapping the points back
to the original grid. The [grid runs](results/repair/cone-scaling.tsv)
and [transformed runs](results/repair/cone-scaling-controls.tsv)
compare `0bacfaa` with `f0f27ff` (`tightridge`), then `f0f27ff`
with `4b1aea9` (`unitgap`). Use the [grid replay commands](plates.md#replay)
with the two builds in each pair. The short comparison used five
alternating rounds on the 90 and 180 grids at 0.5 s and 1e-6.
The eight original grids and all transformed checks used 1e-8
at their stated longer limits. The partial controls used 0.5 s
and 1e-8 for five rounds.

Each build passed all eight original grids at 1e-8 and all 25 other
transformed controls. The smaller shift increased the largest error on
three smaller controls, still within tolerance. It reduced the largest
error in all 20 partial `nql180` pairs. The additional gap check left
the measured residuals unchanged outside the quarter-radius case.
That solve took 2.44 s compared with 2.35 s for the rejected point.
Neither change closed a 180 grid in half a second.

### Repeating the checks on new row scalings

The [replay](results/repair/cone-replay.tsv) compares `0bacfaa` with
`7aab939`. It checks each change of units on both the input submitted
to the solver and the point restored to the original coordinates.
The earlier row-scaling script checked only the restored point.
Run `--linked-controls`, `--controls` and `--large-controls` from the
[replay instructions](plates.md#replay) with `--scale-seed` set to
42, 936047 and 380572 in turn. Reverse the build order on the
second run. The latter two seeds were chosen after both fixes.

The linked grid passed 6/12 calls before and 12/12 after. Every
set of row multipliers with exponents up to 20 caused a timeout
before the fixes. Each quarter-radius replay also failed the
original gap check. The other 75 calls per build passed. Only
the row multipliers vary with the seed. The radius and rounding
cases repeat. These are correctness checks, with other CPU work
running during part of the comparison.

### Sharing CPU candidate conversion

The three CPU engines now share the conversion into the caller's
binary64 slices. This replaced ten loops and removed 17 lines.
For the [point comparisons](results/repair/cpu-exports.tsv) we used
the [32-step procedure](#separating-setup-from-solver-progress)
with a 15 s ceiling. Each of five inputs ran in binary32 and binary64
on `4b1aea9` (`unitgap`) and `7aab939` (`aftercopy`). All 20 calls
reached the iteration limit. All ten pairs matched byte for byte
over the full primal and dual vectors, excluding the timing header.

## Second full replay

At `cff2f1c`, five paired rounds against `1c9a633` gave 460/800
strict passes, up from 410. Every baseline pass survived in its
own round. This was the first replay to include both the shared
supplier proof and the tighter disk checks. The hardware, limits
and order changes match the [first replay](#first-full-replay-after-the-fixes).
Recount the original orders with
`mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair/second --fail-on-loss`.

| Panel | Before | After | Remaining failures per round |
| --- | ---: | ---: | --- |
| [Compact MILP](results/repair/second/mip-cumulative.tsv) | 130/360 | 160/360 | 37 timeouts, 3 rejected bounds |
| [Continuous cones](results/repair/second/cone-final.tsv) | 150/205 | 155/205 | 10 timeouts |
| [Mixed-integer cones](results/repair/second/misocp-final.tsv) | 130/235 | 145/235 | 2 node limits, 16 reference mismatches |

At one second all eleven earlier MILP bound losses became gains.
Of 63 comparable median bounds, 24 improved and 39 tied.
Of 60 median costs, 14 improved, 45 tied and one worsened.
On `csched007` the cost rose from 398 to 400. Its bound rose
from 290.55 to 291 but the gap grew from 27.00% to 27.25%.

At the [36 node caps](results/repair/second/mip-nodes.tsv), costs
improved in 50 pairs and tied in 130. Both bounds and gaps improved in
75 pairs and tied in 105. The median round total fell from 28.645 to
26.697 s, including two new proofs before branching. On just the 34
inputs that both solvers ran to the same cap, the median paired change
was **0.39% slower**. On the [separate panel](results/repair/second/orion-local.tsv)
each build passed 20/60 trials in each order. The original order of
`iis-glass-cov` and shuffled order of `k16x240b` had weaker median bounds.

On the continuous panel, all 50 paired timeouts had a smaller (45)
or identical (5) largest residual. Peak memory fell from 495.1 to
424.9 MB. Against `e0a0a96` on the [eight memory controls](results/repair/second/cone-memory.tsv)
the maximum fell from 613.4 to 417.0 MB. The median total on the full
panel fell from 7.116 to 6.581 s. One chain, `chainsing-50000-3`,
took 25.77 ms instead of 22.45 ms at the same seven iterations.

All 235 mixed-integer cone points per build were feasible. The number
of numerical closures rose from 185 to 225, with 80 reference misses
after the change. The two remaining power schedules reached the node
limit in all five rounds. Median round time fell from 11.170 to 7.112 s.
Across the four input orders every one of the 200 power-schedule pairs
had a cheaper point, a stronger bound and a smaller gap.

## Linear and quadratic controls

The LP and QP harnesses read back the exported points and recompute
primal error, dual error and the gap at 1e-8. These controls are
separate from the 800 pairs above. The builds use the solver code at
`1c9a633` and `4dc4c76`. The LP runner alternates builds by round and
the QP runner rotates them by round and model. All runs used one CPU
thread and the automatic method.

| Panel | Limit | Verified before → after | Median round time before → after | Median paired change |
| --- | ---: | ---: | ---: | ---: |
| [91 Netlib LPs](results/repair/netlib.tsv) | 5 s | 455 → 455 | 2.786 → 2.630 s | −5.58% |
| [138 Maros QPs](results/repair/maros.tsv) | 2 s | 690 → 690 | 1.899 → 1.827 s | −3.79% |

Relative to `1c9a633`, round totals fell in 5 of 5 LP rounds
and 5 of 5 QP rounds. The individual medians rose on 38 LPs
and 40 QPs. The largest increases were 3.62 ms on `pilot87`,
0.67 ms on `80bau3b` and, among QPs, 0.12 ms on `qship04l`.
The `dfl001` LP alone saved 156.43 ms. All twelve `liswet` cases and
the three large `cvxqp` cases had lower medians. The [setup and
iteration checks](quadratic-setup.md) isolate the QP changes.

In all 2,290 records every field except timing matches the five
previous comparisons. The earlier runs used the same baseline with
`cff2f1c` ([LP](results/repair/second/netlib.tsv), [QP](results/repair/second/maros.tsv)),
`2b0703c` ([LP](results/repair/third/netlib.tsv), [QP](results/repair/third/maros.tsv)),
`f015339` ([LP](results/repair/fourth/netlib.tsv), [QP](results/repair/fourth/maros.tsv)),
`5687162` ([LP](results/repair/fifth/netlib.tsv), [QP](results/repair/fifth/maros.tsv))
and `77aab08` ([LP](results/repair/sixth/netlib.tsv), [QP](results/repair/sixth/maros.tsv)).

Every LP also matched its reference objective at 1e-8. On `dfl001`
the gap grew from 1.32e-12 to 2.50e-11 and the reference error from
1.86e-13 to 4.96e-12. Its primal error fell from 1.58e-14 to 8.20e-15.
The other 450 pairs matched on all four errors. See the [reordered
LP controls](hillclimb.md#price-corrections-on-reordered-lps).

Every QP pair matched on all three residuals, the reference error
and the iteration count. The QP verification rule checks the exported
point, timing and solver status. Against the separate 1e-8 reference
test, 46 of 138 QP costs disagreed on **both** builds in every round.
The largest relative difference was 90% on `liswet8`. The 690 KKT
passes therefore include 230 reference misses per build.

We exported `liswet8` with all seven builds at the same tolerance and
time limit. Every coordinate and multiplier matched. The
[rational check](maros.md#full-automatic-qp-sweep) on each export
gave 714.470059 ≤ optimum ≤ 714.470060 for the pinned file. The
[manifest](maros.tsv) still lists 7144.7006.

### Repeating the LP and QP checks

Build `netlib` and `maros` once per revision in release mode
with `direct,threads` and keep the two sets of executables separate.
Set `before` and `after` to the directories with those binaries.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
mise exec -- uv run scripts/compare_netlib.py --tier 2 --solvers before auto \
  --before-binary "$before/netlib" --auto-binary "$after/netlib" \
  --time-limit 5 --tolerance 1e-8 --rounds 5 > netlib.tsv
mise exec -- uv run scripts/compare_qp_splitting.py \
  "before=$before/maros" "after=$after/maros" --method auto \
  --tolerance 1e-8 --time-limit 2 --rounds 5 --jobs 1 > maros.tsv
```

To repeat the rational check for either binary, use

```sh
points=$(mktemp -d)
"$after/maros" --only liswet8 --method auto --tolerance 1e-8 \
  --time-limit 2 --points "$points"
mise exec -- python3 scripts/bound_liswet.py \
  .cache/benchmarks/maros/liswet8.qps "$points/liswet8.tsv"
```

## Applying an integer price step to the full search

When every subtree has the same price step, its minimum over the
whole search has that step too. In `a075332`, jkopt applies the
existing downward-rounded calculation after taking the minimum
over the active node, open siblings, queued nodes and finished
branches. Search still uses fractional prices to order siblings.
The four-item [regression test](../tests/milp.rs) has an LP profit
bound of 62.4 after two nodes. Since every profit is a multiple of
six, 60 is a valid upper bound. The optimum is 48.

The [packing comparison](results/repair/packing-prices.tsv) uses
`cff2f1c` as build 0 and `a075332` as build 1. We enumerated all
subsets on 72 models with two to five capacities and checked their
optima with HiGHS in three input orders. Each cell below covers
three paired rounds in those orders. The deficit sums the differences
between each exact minimum cost and its lower bound.

| Node limit | Stronger bounds out of 648 | Total deficit before → after | Proofs on both | Median paired time change |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 126 | 685.30 → 603 | 45 | +1.78% |
| 3 | 81 | 307.50 → 270 | 171 | +1.01% |
| 7 | 9 | 103.28 → 99 | 495 | +0.18% |
| 500 | 0 | 0 → 0 | 648 | +0.60% |

No bound weakened. All node counts, incumbent costs and missing
incumbents matched. The 500-node comparison took 5,334 nodes per
build. At the two [completed work limits](orion.md#finishing-the-current-relaxation-on-iis-glass-cov)
on `iis-glass-cov`, [all ten pairs](results/repair/cover-prices.tsv)
kept cost 25 and tightened the bound from 14.047766 to 15.

[At one second](results/repair/cover-deadline.tsv) the bound and
gap improved in all 15 pairs, five in each order. The original,
reversed and shuffled orders kept their costs of 25, 24 and 23.
All 30 calls timed out. The original median gap fell from 43.81%
to 40%. Repeat the cover command with `--seconds 1` and
`--node-limit 1000000000`, once per order.

To repeat the packing tests, set `before` and `after` to the two
release CLIs and run

```sh
for size in 6 8 10; do
  mise exec -- uv run scripts/check_packing_prices.py "$before" "$after" \
    --suite "$size" --orders original reverse 561794 --nodes 2 3 7 500 \
    --rounds 3 > "packing-$size.tsv"
done
```

## Skipping zero row prices

Every row still contributes to primal feasibility. In `662ad52`
a zero row multiplier skips the corresponding entries of the
compensated transposed product when the matrix coefficient is finite.
The guard matters because scaling can overflow a coefficient. The
tests check that case and cancellation across a zero price.

Five paired rounds compared `a075332` with `662ad52` on the
[34 matched node counts](results/repair/zero-prices.tsv) from the
[second replay](#second-full-replay). Total solve time fell by 0.17%
to 0.51% per round. The median paired reduction was 0.37%. Nineteen of 34
median times fell. All 170 point costs matched. One bound rose from 3,482.326 to 3,482.424
on `ran14x18-disj-8` and 169 tied. All 340 solves hit their node
limits. Running to a fixed node count still allows time-dependent
choices within each search.

We discarded two alternatives. Skipping zero primal entries as well
cut total instructions by 3.27% across 34 inputs in a diagnostic run
but slowed ten of eleven median times in a three-round pilot. Skipping
every zero price without checking the coefficient saved 0.78% in three
paired rounds but left a finite column sum after an overflow.

We repeated the [LP and QP checks](#repeating-the-lp-and-qp-checks)
on the solver code at `cff2f1c` and `662ad52`. All 455 LP pairs and
690 QP pairs matched on each independent residual, the reference
error and the pass decision. Every QP iteration count matched too.
The median changes in round time were +0.012% for LP and −0.017%
for QP.

## Trading start times between jobs

The [second replay](#second-full-replay) raised the one-second median
cost of `csched007` from 398 to 400. A job that could start earlier
may first need a different job to release its slot. In `b56f495`
a single pass tries a cheaper start after following the root LP.
If a capacity row blocks it, the solver tries moving another job
using that capacity. Total delay must fall and every affected
projected row must still pass. The pass shares the
original work allowance and skips models that charge for a shared
peak. An LP with the switches fixed checks the completed assignment.
The solver keeps the better of this point and the first checked one.

We compared `662ad52` and `b56f495` on [three public schedules](results/repair/start-times.tsv).
Each ran for five alternating pairs in the original order, in reverse
and with permutations 435216, 240060 and 735249 of both axes. With
[the original node caps](#repeating-a-fixed-cap) every call used its
full allowance. Costs and gaps fell in 50 pairs and tied in 25.
The 65 tied bounds include all original orders. Two shuffled cases
lost one bound unit in all five pairs each. The median paired time
change was −0.07%.

At one second, 49 costs and gaps fell, 25 tied and one rose. All
150 solves timed out. The original `csched007` reached 396 in all
five runs. The previous build reached 400 four times and 395 once.
The bound strengthened in five pairs and weakened in ten.

| Original order | Node cap | Median cost at cap | Median cost at 1 s | Median bound at 1 s |
| --- | ---: | ---: | ---: | ---: |
| `csched007` | 920 | 407 → 397 | 400 → 396 | 291 |
| `csched008` | 1,401 | 173 | 173 | 171 |
| `csched010` | 950 | 491 → 479 | 486 → 476 | 357 → 356 |

The [small comparison](results/repair/start-choices.tsv) enumerates all
combinations of four starts per job for five to seven jobs. A sequential
assignment guarantees feasibility. Each suite uses the same jobs,
with capacity modeled through changes in load or direct sums,
and a separate suite minimizes peak delay. Each limit has 648
pairs across 24 seeds, three formulations, three layouts and
three rounds. HiGHS independently checked the generator in tests.

| Node limit | Optimum costs per build | Proofs per build | Total nodes per build |
| ---: | ---: | ---: | ---: |
| 1 | 147 | 6 | 648 |
| 16 | 510 | 438 | 6,324 |
| 500 | 648 | 648 | 15,924 |

The two builds matched every bound. Four interrupted pairs on
`balances` seed 527051 had different costs. Two rose at one node,
and one fell and one rose at 16 nodes. Both builds sometimes assigned
very large delays to a feasible schedule. The reversed input returned
a cost above 190,000 at the first node, against an optimum of 35.
The [completion check](#pricing-the-continuous-part-of-a-feasible-projection)
below isolates this issue.

Repeat the public runs with the [matched-node command](#repeating-a-fixed-cap)
and `--names csched007 csched008 csched010`. For one second add
`--seconds 1 --node-limit 1000000000`. Repeat the generated checks with

```sh
for suite in balances direct peak; do
  mise exec -- uv run scripts/check_start_choices.py "$before" "$after" \
    --suite "$suite" --seed 527031 --count 24 --rounds 3 \
    --orders original reverse 297114 --nodes 1 16 500 > "starts-$suite.tsv"
done
```

## Pricing the continuous part of a feasible projection

The feasibility pump projects onto a nearby integer assignment.
The projection objective leaves continuous delays unpriced. On
the seven-job input above, the first checked assignment paid
roughly 30,000 for each delay. The original rows really do allow it.

In `a9b226d`, when a priced continuous coordinate can improve
inside its bounds, the pump fixes the integers and uses its existing
LP allowance to minimize the original cost. The first feasible point
and its timestamp survive an interruption or a failed check. Without
continuous columns the pump checks the assignment once without copying
the point. Unit tests cover both objective directions and a zero
iteration allowance.

The [paired checks](results/repair/start-completions.tsv) compare
the solver at `b56f495` and `a9b226d`. On the [same generated
schedules](#trading-start-times-between-jobs), all 12 affected costs
reached 35, the exhaustive optimum. The worst first-node cost on
the reversed input fell from 211,206.68 to 35. Every other cost
and every bound matched. Proof counts held and total nodes at the
500-node cap fell from 15,924 to 15,912. Median paired solve time
rose 0.53% at that cap.

On a fresh 48 seeds, one additional first-node cost reached the
optimum of 10, down from 10.7989. All remaining costs and all bounds
matched. At 500 nodes both solvers proved 432/432 optima. Total nodes
fell from 10,974 to 10,973 and the median paired solve time rose 0.56%.
To repeat, use the same commands with `--seed 604987 --count 48
--rounds 1 --orders original reverse 834092`. In the combined file,
build 0 is the earlier solver and build 1 adds the LP check.

## Checking capacity in both halves of a packing

In `markshare2`, repeated neighborhood searches fix enough binary
choices to solve a packing with at most eight resources. The solver
lists feasible subsets of each half and looks for compatible pairs.
The same check now handles both steps. Subtract the known feasible
loads from capacity and test the proposed additions against the
remainder. The fixed arrays have zeros in unused slots, so the code
can compare all eight at once. The test puts a conflict in the last
row, with one subset already using 65,535 units.

The [enumerated trials](results/repair/unused-capacity.tsv) used
`a9b226d` and `afbd969`. The 48 models each have ten binary choices
and one to eight capacities. Feasible subsets pay a separate price
for each unused unit. All 432 pairs proved the optimum before
branching. Median solve times were 22.29 and 20.38 µs. The median
paired change was −8.48%. Changing just the matching loop in a pilot
added 1.53% on these small cases.

On [five orders of `markshare2`](results/repair/packing-capacity.tsv),
the median paired time change at 78,700 nodes was −11.15%. The
original order fell from 765 to 669 ms. All 25 pairs kept their
costs, bounds and gaps. All 25 timed pairs also tied on quality.
With one second available the solver visited 6.71% to 11.83%
more nodes per pair, a median gain of 9.46%. Every call still
timed out.

Use the [fixed cap commands](#repeating-a-fixed-cap) with `--names markshare2`
in the original order, in reverse and with shuffles 475831, 772922
and 536096. For the one-second runs add `--node-limit 1000000000
--seconds 1`. For the enumerated checks run

```sh
mise exec -- uv run scripts/check_packing_prices.py "$before" "$after" \
  --suite slacks --seed 872019 --count 48 --orders original reverse 561794 \
  --nodes 1 --rounds 3 > unused-capacity.tsv
```

## Derivatives of linked cone coordinates

The second full replay showed a timing loss on `chainsing-50000-3`
despite the same seven Newton steps. Each cone coordinate has just
one defining equality outside its cone. In `ee30e12`, the forward
and reverse passes omit that coordinate when reading the remaining
terms. Gradient, curvature and bound arrays now end at the last
independent variable or loss value. Primal and dual outputs still
cover the entire original problem.

In [five paired rounds on nine chains](results/repair/chain-times.tsv),
the median time fell on all nine models against each reference. Each
pair used the same number of iterations and had identical independently
checked residuals, objectives and reference errors. All 180 calls passed
at 1e-6 in 0.5 seconds on one CPU thread in binary64.

| Median setup and solve time | `1c9a633` → `ee30e12` | `662ad52` → `ee30e12` |
| --- | ---: | ---: |
| `chainsing-50000-1` | 37.13 → 34.29 ms | 35.73 → 33.93 ms |
| `chainsing-50000-2` | 29.32 → 27.14 ms | 28.57 → 27.74 ms |
| `chainsing-50000-3` | 21.66 → 19.10 ms | 25.81 → 19.54 ms |
| All nine per round | 107.04 → 97.68 ms | 107.99 → 98.99 ms |

The median paired changes in total time were −8.59% and −8.88%.
Two individual calls were slower against the first reference and
five against the second. Peak process memory fell from 294.9 to
225.9 MB against the original build. Earlier changes already account
for most of that saving. Against `662ad52` median peak memory rose
1.38% on `chainsing-50000-2` and fell 2.88% on `chainsing-50000-3`.

The [full export checks](results/repair/chain-exports.tsv) use
`afbd969` (`chainbefore`) and `ee30e12` (`chainafter`). SHA-256 covers
every coordinate after the leading time line. At a fixed cap of
128 iterations, all 18 pairs matched byte for byte. The nine binary64
pairs finished in seven iterations each. All nine binary32 pairs
hit the cap. The single-threaded automatic Newton path requires
binary64. Binary32 uses PDHG.

In the single half-second export, every binary64 pair matched and
eight binary32 pairs matched. The remaining binary32 pair stopped at
different iterations on `chainsing-50000-1`. In [five more paired
rounds](results/repair/chain-f32.tsv) only `chainsing-1000-1` passed,
five times on each build. Both builds timed out on the other 40
calls. The worst residual improved in eight of those pairs, held in
25 and worsened in seven. On `chainsing-50000-1` the median rose
from 0.00431 to 0.01586. A run reaching 57 steps instead of 56 can
account for that difference. These trials also ran past the nominal
time limit, by up to 427 ms including setup.

Repeat the [continuous cone comparison](hillclimb.md#final-half-second-cone-comparison)
with `--only` followed by the nine `chainsing` names in the table
file, then with `--precision f32`. To repeat the fixed-work checks,
set `settings.iteration_limit = 128` after constructing the default
settings in a local copy of `benchmarks/harnesses/cblib.rs`. Use
`--method auto --device cpu --tolerance 1e-6 --time-limit 15` and
`--point` for the export. For the timed exports use the unmodified
harness with `--time-limit 0.5`.

## Simplex pivots and temporary assignments

During a triangular basis solve, dividing by an exact unit diagonal
leaves the pivot component unchanged. `3e076a3` skips that division
and store for unpacked updates. Doing the same in packed updates
raised the time by 0.22% in a six-model pilot, so we left those alone.

We repeated the [34 equal node counts](#skipping-zero-row-prices) with
`89ce0a1` and `3e076a3`. All [170 paired costs](results/repair/unit-diagonal.tsv)
matched. The bound rose from 3,482.326 to 3,482.424 in one pair on
`ran14x18-disj-8` and tied in the other 169 pairs. The median time
fell on 26 of 34 models. The largest increase was 0.8% on `neos-480878`.
Summed over all models, solve time fell in all five rounds by
0.70% to 1.19%, with a median reduction of 0.81%.

Two changes simplify temporary assignments. In `89ce0a1` the RINS
neighborhood borrows the incumbent while expanding a partial solution.
It previously copied the entire point. While trying a different start
time, scheduling temporarily removes a job from its resource totals.
A test that interrupted this step left the job selected but its
resource usage at zero. `bf18dc3` restores the job on interruption
and shares the feasibility check with two-job moves. The caller
already discarded the interrupted assignment.

Separate three-round checks compared each change with the same code
without it, using the [original node limits](#fixed-work-on-integer-models).
Costs and bounds matched for all [18 RINS pairs](results/repair/rins-borrow.tsv)
and [nine schedule pairs](results/repair/schedule-stop.tsv).

## Box rows between cone projections

The CPU PDHG iteration in `a48d306` processes each run of ordinary
row bounds together. We compared the change against the cone code
in `ee30e12`. The [fixed-work check](results/repair/cone-boxes.tsv)
uses the same 128-step export procedure as the [chain check](#derivatives-of-linked-cone-coordinates),
with `--method pdhg --time-limit 20`. It covers nine chains and six
larger cone problems in both precisions, five pairs per model.
All 150 pairs had identical primal and dual exports and reported
errors. All reached the iteration cap.

Median setup plus solve time fell for all 15 models in each precision.
The median of the 15 changes was −3.24% in binary32 and −2.95% in
binary64. Of the 150 individual pairs, 149 were faster.

In [separate half-second binary32 runs](results/repair/cone-boxes-timed.tsv),
both versions verified just 5 of 60 solves. Of the remaining 55 pairs,
ten had a smaller maximum residual and 40 tied. The five worse cases
all came from `chainsing-50000-1`. The new code reached steps 62–63
instead of 57–61. The median objective gap rose from 0.00619 to 0.01175,
despite lower median primal and dual errors. The nominal limit applies
to the solve. The largest elapsed time including setup was 0.912 s.

## Single precision on linked square losses

Each rotated cone here represents a squared loss, with separate
equalities defining its arguments. `7f01015` lets the automatic solver
eliminate the linked coordinates in binary32 on one CPU thread.
The reduced Newton steps keep the matrix and iterates in the requested
precision. On return, we restore the original active bounds, recompute
the eliminated coordinates and recover their prices in binary64.
The solver checks the full original problem before accepting the point.
A failed trial leaves the remaining budget for PDHG.

A separate [deadline check](results/repair/cone-deadlines.tsv) compares
`a48d306` with `26bcb99`. If verification finishes late, the solver keeps
the point and returns `TimeLimit`. All 45 double-precision chain pairs
met their deadlines with identical residuals and reference errors.

### Results on two families of losses

We paired `26bcb99` with `7f01015` over five alternating rounds.
The public set contains nine `chainsing` models. The generated set
has 36 models with 4, 32 or 256 projections onto half-lines and
closed-form costs and prices. It swaps the two rotated coordinates, alternates active and
free targets, and tests both signs of one-sided bounds. We verified
the reference points before solving. The limits were 0.5 s per public
model and 0.05 s per generated model. Time includes setup. Each time
in the table is the median of five round totals.

| Panel | Bits | Tolerance | Verified | Round time (ms) | New maximum residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| [CBLIB](results/repair/chain-newton-f32.tsv) | 32 | 1e-6 | 5/45 → 45/45 | 5,042.475 → 101.131 | 4.60e-07 |
| [CBLIB](results/repair/chain-newton-f64.tsv) | 64 | 1e-6 | 45/45 → 45/45 | 100.764 → 98.090 | 1.17e-12 |
| [CBLIB](results/repair/chain-newton-tight-f32.tsv) | 32 | 1e-8 | 15/45 → 45/45 | 4,303.869 → 106.671 | 1.17e-12 |
| [Generated](results/repair/square-controls-f32.tsv) | 32 | 1e-6 | 150/180 → 180/180 | 699.932 → 1.462 | 9.95e-08 |
| [Generated](results/repair/square-controls-f64.tsv) | 64 | 1e-6 | 180/180 → 180/180 | 1.422 → 1.408 | 2.87e-16 |
| [Generated](results/repair/square-controls-tight-f32.tsv) | 32 | 1e-8 | 180/180 → 180/180 | 430.906 → 1.557 | 4.37e-15 |
| [Generated](results/repair/square-controls-tight-f64.tsv) | 64 | 1e-8 | 180/180 → 180/180 | 1.418 → 1.420 | 2.87e-16 |

The public check uses the original KKT residuals and any certified
objective interval. It reports the difference from a rounded archive
value separately. At 1e-8, 30 of the 45 new binary32 costs differ
from that value by more than 1e-8 relative, at most 4.31e-8. At
1e-6 all 45 met both tests. The generated cases require the analytic
cost as well as the residual checks. The binary64 results had identical
errors on all 405 pairs. On the tighter generated panel their median
round took 0.002 ms longer.

At 1e-6, median binary32 time on `chainsing-50000-1` fell from 719.24
to 36.28 ms. Across all nine public models the highest peak process
memory fell from 396.9 to 252.2 MB. Each of the 45 binary32 pairs
had a lower maximum residual. These timings apply to the recognized
structure and include the earlier timeouts.

An early version lost three generated binary32 passes at 1e-8. At
that tolerance, rounding a free coordinate to binary32 can leave a
residual above the target. For a requested accuracy finer than
`f32::EPSILON`, we now solve for one binary32 correction using
the residual at the reconstructed point. The correction consumes
an iteration and respects the budget reserved for PDHG. Bypassing
the trial at that precision also kept all 180 generated passes, but
took 429 ms per round in the pilot.

### Repeating the square checks

Use the [CBLIB commands](hillclimb.md#final-half-second-cone-comparison)
with `--only` followed by the nine chain names and the indicated
precision and tolerance. To repeat the generated checks, run the
command below for each combination in the table. On systems without
the macOS process counters, omit `--counters`.

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$before" "$after" --squares --precision f32 --rounds 5 \
  --time-limit .05 --tolerance 1e-6 --counters
```

## Third full replay

At `2b0703c`, the [three original-order panels](results/repair/third/)
held all 410 baseline passes and reached 460 of 800 in five rounds.
The [compact MILP panel](results/repair/third/mip-cumulative.tsv) again
passed 32 of 72 cases each round. The median cost on `csched007` fell
from 398 to 396. For the first time, all the previously weaker median
costs and bounds from the compact replays improved on `1c9a633`.

| Metric at 1 s | Better median | Tied median | Worse median | Individual losses |
| --- | ---: | ---: | ---: | ---: |
| Cost | 16 | 44 | 0 | 0/300 |
| Bound | 25 | 38 | 0 | 2/315 |
| Gap | 25 | 35 | 0 | 0/300 |

The denominators require a checked result from both builds. The new
reference rejection on `neos-3754480-nidda` removes its five rows
from these comparisons. Both individual losses were on `csched010`.
Its bound fell from 356.31 to 356 in two rounds, and rose to 357 in
three. In every round the schedule cost fell from 486 to 476.

At the [36 fixed caps](results/repair/third/mip-nodes.tsv), costs
improved in 60 pairs, bounds and gaps in 75 each. The rest tied.
Including two new proofs before branching, the median paired change
in total time was −8.57%. For the 34 models that reached identical
counts, every round took less time, with a median change of −1.39%
after the [0.39% increase](#second-full-replay) in the second replay.
The largest three increases at fixed work were `neos-4954672-berkel`
(+20%), `tr12-30` (+15%) and `ran14x18-disj-8` (+11.8%). All three
returned cheaper points and stronger bounds. `bppc4-08` took 5.6%
longer at the same cost of 53 and bound of 52.

The [12 separate cases](results/repair/third/orion-local.tsv)
retained 20/60 passes per order. All three median bounds on
`iis-glass-cov` rose to 15. The remaining weaker median bound was
on `k16x240b` with shuffle seed 741607. The bound declined from
7,775.28 to 7,771, the cost fell from 13,349 to 12,914 and the
relative gap fell from 41.75% to 39.83%. Two individual gaps widened,
one each on `iis-glass-cov` and `neos-4736745-arroux`.

The [continuous cone panel](results/repair/third/cone-final.tsv)
retained every strict pass and added `db-shear-wall`. The median round
total fell from 7.116 to 6.582 s. The median on `chainsing-50000-3`
fell from 22.54 to 18.87 ms. Among the 50 shared timeouts, 45 largest
residuals fell and five tied. Of the 150 common passes, 145 matched.
On `qssp90` the gap increased from 2.500941e-9 to 2.500943e-9.
Peak memory fell from 495.1 to 424.6 MB, and from 613.4 to 424.6 MB on
the [eight controls](results/repair/third/cone-memory.tsv)
against `e0a0a96`.

All 235 [mixed-integer cone points](results/repair/third/misocp-final.tsv)
on each build passed feasibility. The number of numerical closures per
round rose from 37 to 45. The repaired build still missed 16 published
costs per round and stopped at 100,000 nodes on two schedules. Median
round time fell from 11.170 to 7.119 s. Across four
column orders all 200 paired power schedules returned cheaper points,
stronger bounds and narrower gaps.

Recount the passes and check all 180 fixed-cap pairs with

```sh
mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair/third \
  --node-source benchmarks/results/climb/mip-cumulative.tsv --fail-on-loss
```

## Fourth full replay

The [72 compact models](results/repair/fourth/mip-cumulative.tsv)
passed 26 times per round at `1c9a633` and 33 at `f015339`. The
[peak scheduling proof](peak-loads.md) closed `bppc4-08`, bringing
its median solve time down from the one-second limit to 3.20 ms. All
130 earlier passes held. Each round still had 36 timeouts and the
same three reference rejections as in the third replay.

At one second, 16 of 60 comparable median costs fell, 26 of 63 median
bounds improved and 26 of 60 median gaps narrowed. The other medians
tied. There were 80 individual cost improvements and no cost increases.
Of 315 comparable bounds, 127 improved and two weakened. On `csched010`
the cost fell from 486 to 476 in all five pairs, with one bound
down from 356.31 to 356. On `neos17` a 3,604-node run fell short of
the bound at 3,606 nodes and widened the gap from 0.157535 to 0.157554.
The other 299 individual gaps improved in 128 pairs and tied in 171.

At the [36 fixed caps](results/repair/fourth/mip-nodes.tsv), costs
improved in 60 of 180 pairs and bounds and gaps improved in 80.
All remaining values tied. The median paired time change was −11.03%
including three new proofs before branching. On the other 33 models
every round finished 1.01% to 1.59% sooner, with a median change
of −1.25%. The three largest increases in median time were on models
where solving the branch LPs took longer. Each gained both a cheaper
point and a stronger bound.

| Model | Nodes | Median time | Median gap at that cap | Median gap at 1 s |
| --- | ---: | ---: | ---: | ---: |
| `ran14x18-disj-8` | 1,292 | 1.242 → 1.490 s | 39.24% → 7.78% | 17.48% → 7.84% |
| `neos-4954672-berkel` | 772 | 0.799 → 0.957 s | 47.78% → 35.33% | 47.97% → 33.56% |
| `tr12-30` | 2,010 | 1.012 → 1.168 s | 17.57% → 7.68% | 17.53% → 7.66% |

On the [12 separate cases](results/repair/fourth/orion-local.tsv)
the [freight calculation](freight.md) lifted passes from 20 to 25 of
60 in each of the three orders. It closed `k16x240b` at 11,393 in all
15 trials. All other comparable median costs tied. Median bounds and
gaps improved in eight model and order combinations each and tied
elsewhere. Three individual bounds weakened and gaps widened, twice
on `iis-glass-cov` and once on `neos-4736745-arroux` with shuffle 741607.

We repeated the [four models with weaker individual bounds](results/repair/fourth/near-bounds.tsv)
at both node counts around the loss. Each cap had five alternating
pairs. The ceiling was three seconds, except for 1.4 s on the shuffled
`neos-4736745-arroux`. A longer allowance can change the number
of cuts, even with an unchanged node cap.

On `csched010` the lower bound fell from 356.31 to 356 at 1,409 nodes
and rose from 356.31 to 357 at 1,515. Costs fell from 486 to 476 and
gaps narrowed in all ten pairs. On `neos17`, costs, bounds and gaps
tied at 3,604 and 3,606 nodes. The longer ceiling can change the search,
so these checks measure sensitivity to the cap and leave the timed
losses in the record.

At 49 and 50 nodes on `iis-glass-cov`, the cost held at 25 and the
bound rose from 14.0478 to 15 across all ten pairs. At 782 and 784
nodes on `neos-4736745-arroux` the costs tied. Six bounds improved
and four tied, with the same counts for gaps. Across all four models
none of the 40 pairs had a higher cost or a wider gap.

The [cone tests](results/repair/fourth/cone-final.tsv) retained all 150
passes and added five on `db-shear-wall`. The median round took
6.583 s, down from 7.138 s. Median overrun on timeouts fell from
41.11 to 2.23 ms. The largest error fell in 45 of 50 shared timeouts
and tied in the other five. Among common passes, only `qssp90` changed,
from a gap of 2.500941e-9 to 2.500943e-9. Peak memory fell from
495.1 to 425.1 MB. The [eight memory controls](results/repair/fourth/cone-memory.tsv)
also peaked at 425.1 MB, down from 613.4 MB against `e0a0a96`.

The [mixed-integer cone tests](results/repair/fourth/misocp-final.tsv)
returned 235 feasible points on each build. Numerical closures rose
from 37 to 45 of 47 per round, with 16 of those 45 missing the
published cost tolerance. The same two schedules reached 100,000
nodes. The median round fell from 11.129 to 6.970 s. All 200 pairs
of power schedules across four column orders improved their cost,
bound and gap.

Together the three panels passed 465 of 800 checks, up from 410
with no losses. Check this run and the fixed node limits with

```sh
mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair/fourth \
  --node-source benchmarks/results/climb/mip-cumulative.tsv --fail-on-loss
```

### Skipping the first triangular updates

A [discarded trial](results/repair/forward-controls.tsv) started each
forward solve at the first pivot that could read a nonzero entry
when the input had at most eight entries. It added an index during
factorization and required tracking short inputs on small problems.
All 15 fixed-node pairs against `f015339` agreed on cost, bound and
gap. The three round totals fell 0.18% to 0.26%, but median time
rose 0.7% on `ic97_potential` and fell at most 0.2% on two of the
three slowest cases. We kept the simpler triangular loop.

## Precision and Metal controls

The [CPU precision panel](results/repair/cpu-precision.tsv) at
`5687162` used `afiro`, `sc50a`, `sc50b` and `assignment-64`.
Each model had 20 permutations, two tolerances (1e-6 and 1e-8)
and three modes (`f32`, `f64` and the reference implementation).
All 480 points passed. The largest ratio of a residual to its
requested tolerance was 0.729 or less.

On the M5 Pro, [five native Metal trials](results/repair/metal-sessions.tsv)
per shape used the [cone session test](cone-displacement.md).
Each trial changed costs and upper bounds over four calls to one
solver. All 80 calls reached `Optimal` within 2,048 iterations and
three seconds per call. The largest reported primal error, dual
error or gap was 5.46e-7 against 1e-6. The separate analytic checks
had a largest error of 1.66e-6 against 1e-4.

| Rows | Shape | Median for four calls, excluding setup |
| ---: | --- | ---: |
| 13 | Three short cones | 23.15 ms |
| 4,175 | Uniform, width 4 | 16.33 ms |
| 21,186 | Uniform, width 65 | 25.73 ms |
| 72,455 | Mixed widths | 58.69 ms |

These checks cover one build. The device test used `wgpu` and
binary32. CUDA and native GPU binary64 remain untested here.

```sh
JKOPT_PANEL_REQUIRE=true mise exec -- cargo test --release --locked -p jkopt \
  --lib pdlp::precision::panel -- --exact --ignored --nocapture
WGPU_BACKEND=metal JKOPT_CONE_TRIALS=5 mise exec -- cargo test --release \
  --locked -p jkopt --features wgpu --test conic wgpu_projection_sessions \
  -- --ignored --nocapture --test-threads=1
```

## Fifth full replay

At `5687162` the [compact panel](results/repair/fifth/mip-cumulative.tsv)
kept all 130 passes from `1c9a633` and added 35. The median round
fell from 44.80 to 36.80 s. Each round had 33 passes, 36 timeouts
and three rejections. Sixteen of 60 comparable median costs fell,
26 of 63 bounds improved and 26 of 60 gaps narrowed. The other
medians tied. Of 315 individual bounds, 128 improved and two
weakened. Both losses came on `csched010`, where 356.31 fell to 356
in rounds three and four. The other three reached 357. All five
costs fell from 486 to 476. No comparable cost or gap worsened
in any round.

At [fixed node limits](results/repair/fifth/mip-nodes.tsv), 60 costs
fell, 80 bounds rose and 80 gaps narrowed. All other comparisons
tied across 180 pairs. Median total solve time fell from 28.8225 to
25.6693 s. The median paired change was −10.86% across 36 models
and −1.19% on the 33 with identical node counts. All five totals
fell both ways.

The [separate panel](results/repair/fifth/orion-local.tsv) again
rose from 20 to 25 passes out of 60 in each of the three orders.
All 15 new proofs came on `k16x240b`. Of 33 comparable median
bounds, seven rose, 25 tied and one fell. On `iis-glass-cov` in
the original order, the bound fell from 14.04777 to 14 in three
pairs, then rose to 15 in the last two. The cost held at 25,
so the median gap widened from 43.81% to 44%. Every other
comparable cost, bound and gap held or improved in every pair.

The [cone replay](results/repair/fifth/cone-final.tsv) kept the 150
earlier passes and added five on `db-shear-wall`. Median round time
fell from 7.144 to 6.586 s and median overrun on timeouts fell
from 40.85 to 2.80 ms. The largest residual fell in 45 of 50
common timeouts and tied in the other five. Only `qssp90` changed
among the common passes, with a gap of 2.500943e-9 after 2.500941e-9.
Peak memory fell from 495.1 to 425.0 MB. The [eight memory controls](results/repair/fifth/cone-memory.tsv)
peaked at 417.1 MB, down from 613.5 MB on `e0a0a96`.

Both builds returned 235 feasible points on the [mixed-integer cone panel](results/repair/fifth/misocp-final.tsv).
Per round, numerical closures rose from 37 to 45 of 47, with
16 of 45 outside the reference tolerance. Two schedules again hit
the node limit. Median round time fell from 11.157 to 7.066 s.
All 200 power schedule pairs improved their costs, bounds and gaps
across the four orders.

The three main panels retained every earlier pass and rose from
410 to 465 out of 800. To check the saved results and fixed limits,
run the following command.

```sh
mise exec -- python3 scripts/report_solver_pairs.py benchmarks/results/repair/fifth \
  --node-source benchmarks/results/climb/mip-cumulative.tsv --fail-on-loss
```

### Time to the earlier cost and bound

For five models with higher median time at the full cap, we took
[fresh measurements](results/repair/earlier-work.tsv) at one node,
then 25%, 50%, 75%, 80% and 100% of that cap, rounding down.
Each comparison used five alternating pairs with a three-second
ceiling. The first qualifying cap is the smallest **tested** limit
at which `5687162` matched or improved the full-cap cost, bound and
gap of `1c9a633` in all five pairs. The times and gaps are medians
at the two listed caps. These are independent runs, so this test
does not determine the exact time when a search first crossed each
threshold.

| Model | Full cap | Earlier time | First qualifying cap | Later time | Earlier gap | Later gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ran14x18-disj-8` | 1,292 | 1.2421 s | 646 | 1.0780 s | 39.24% | 7.97% |
| `neos-4954672-berkel` | 772 | 0.8013 s | 193 | 0.3258 s | 47.78% | 36.23% |
| `tr12-30` | 2,010 | 1.0209 s | 1,005 | 0.7337 s | 17.57% | 7.75% |
| `misc07` | 5,311 | 0.7365 s | 5,311 | 0.7478 s | 26.72% | 25.62% |
| `ic97_potential` | 4,707 | 0.7907 s | 1,176 | 0.2458 s | 4.82% | 4.82% |

On four models the qualifying calls finished sooner than the
baseline at its full cap in each pair. The two builds already tied
on `ic97_potential` at every matched cap. Both reached 4,064 with
a bound of 3,868 by 1,176 nodes, so this row shows where the search
stalled. On `misc07` the later build took longer in all five pairs
at the full limit. Its cost held at 2,810 and its bound rose from
2,059.14 to 2,090.

Across all 150 comparisons at **identical** caps, 85 costs fell,
105 bounds rose and 110 gaps narrowed. The other results tied.
All calls reached their limit with a verified feasible point.

The baseline on `ran14x18-disj-8` ran 16 rounds of cuts in the new
full-cap calls. Two of its earlier five runs reached 17 rounds,
bringing the cost down from 5,718 to 4,829 and the bound up from
3,474.54 to 3,474.63. All five later calls at 646 nodes also beat
those two results. The fixed cap limits the node count, while cut
generation still has a separate time budget.

Set `before` to the `1c9a633` binary and `after` to the `5687162` binary.
For example, to repeat the half-cap measurement on `tr12-30`, run

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --names tr12-30 --node-limit 1005 --seconds 3 --rounds 5
```

### Refining the last interval on `misc07`

The first sample left a wide interval on `misc07`. At 80% of the
node limit the new bound of 2,055 was still below the earlier full
bound of 2,059.14. We added [three intermediate limits](results/repair/misc07-checkpoints.tsv)
with the same builds, order, time ceiling and five alternating pairs.
The cost was 2,810 throughout.

| Fraction | Nodes | Earlier time | Later time | Earlier bound | Later bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | 4,514 | 0.6365 s | 0.6485 s | 2,032.50 | 2,070 |
| 90% | 4,779 | 0.6691 s | 0.6829 s | 2,041.15 | 2,080 |
| 95% | 5,045 | 0.7009 s | 0.7146 s | 2,050.83 | 2,080 |

All 15 later calls beat the earlier full bound in less than the
earlier full time. At each equal limit the later median was still
12 to 14 ms slower. To repeat these measurements use `--names misc07`
and the listed node counts in the preceding command.

## Sixth full replay

At `77aab08` the [compact panel](results/repair/sixth/mip-cumulative.tsv)
again gained seven passes per round against `1c9a633`, rising from
26 to 33 of 72. All 17 cost and bound medians that had regressed in
the original comparison or an earlier replay now improved. Of 60
comparable costs and gaps, 16 costs fell and 25 gaps narrowed.
Twenty-five of 63 bounds rose. The remaining medians tied. Only
two individual comparisons weakened, both on `neos17`. In rounds
two and four it reached nine and five fewer nodes. Both gaps widened
by less than 0.00008. At 2,698 nodes, all five pairs tied.

The [start-time changes](starts.md) cut the original-order median
cost from 398 to 362 on `csched007` and from 486 to 436 on
`csched010`. On the latter, the bound rose from 356.31 to 358.
At [fixed caps](results/repair/sixth/mip-nodes.tsv), median total
time fell from 28.9297 to 25.7458 s. The median paired change was
−11.01% across all 36 models and −1.34% on the 33 with identical node
counts. All five totals fell both ways. At 950 nodes `csched010` took
50.0% longer, with a better cost and bound. Across the 180 pairs,
60 costs fell, 80 bounds rose and 80 gaps narrowed. All other
comparisons tied.

The [separate panel](results/repair/sixth/orion-local.tsv) kept the
15 new proofs on `k16x240b`, with 25 passes out of 60 in each order.
Every comparable cost, bound and gap tied or improved. [Long set
covers](covers.md) recovered the previous loss on `iis-glass-cov`.
In the original order its median bound rose from 14.04777 to 16,
its cost fell from 25 to 21 and its gap fell from 43.81% to 23.81%.

The [cone replay](results/repair/sixth/cone-final.tsv) retained all
150 passes and added five on `db-shear-wall`. The median round fell
from 7.145 to 6.583 s. Among 50 common timeouts, the largest residual
fell in 45 pairs and tied in five. The five successful `qssp90` gaps
rose by 2.25e-15, staying below 2.51e-9. Peak resident memory fell
from 495.1 to 425.1 MB. On [eight memory controls](results/repair/sixth/cone-memory.tsv)
it fell from 601.7 MB at `e0a0a96` to 417.1 MB.

Both builds found feasible points on all 235 original-order
[mixed-integer cone trials](results/repair/sixth/misocp-final.tsv).
Per round, numerical closures rose from 37 to 45 of 47 and reference
passes rose from 26 to 29. Two schedules again hit the node limit.
Median round time fell from 11.129 to 6.960 s. All 200 power
schedule pairs across four orders had cheaper points, stronger
bounds and narrower gaps.

On [91 LPs](results/repair/sixth/netlib.tsv) and
[138 QPs](results/repair/sixth/maros.tsv), every KKT check passed.
All 2,290 records matched the previous four comparisons apart from
timings. Total times fell in all five pairs on both panels, with a
median paired change of −4.23% on LPs and −2.63% on QPs. Individual
medians rose on 71 LPs and 42 QPs. On the LPs the median increase
among slower cases was 26 µs. Four rose by over a millisecond.
All three large `cvxqp` models and `liswet1` through `liswet11`
ran slower than the baseline in each of the last five comparisons.
