# Scheduling start choices under shared capacity

At **100 ms**, the new search found a feasible schedule in all 75
calls, up from zero. At **50 ms**, it found 29. None of the three
public problems closed its optimality gap in these tests. On
[small independent groups](#when-independent-starts-can-be-solved-exactly),
the solver proved the optimum before branching on 486 fresh layouts.

## Three public schedules

The [paired trials](results/repair/start-candidates.tsv) marked
`finalstarts` compare `4344207` and `bb57e19`. Each problem has
50 jobs. `csched007` and `csched010` charge for each delayed job.
`csched008` minimizes the makespan. All three are development
cases. They also appear in the [full regression study](regressions.md#results-after-the-repairs),
which compares against the earlier `1c9a633`.

We ran five alternating pairs per model in the original order,
in reverse and with shuffles `435216`, `240060` and `735249`.
Each shuffle permutes rows and columns. Each row of the table
covers 75 pairs. **Points** counts calls with a checked feasible
answer on the earlier and later build. Each other column counts
**better / tied / worse** outcomes among pairs where both builds
reported the metric. A dash means there were no such pairs.

| Budget | Points | Cost | Lower bound | Gap |
| --- | ---: | ---: | ---: | ---: |
| 50 ms | 0 → 29 | — | 10 / 65 / 0 | — |
| 100 ms | 0 → 75 | — | 50 / 25 / 0 | — |
| 200 ms | 0 → 75 | — | 50 / 25 / 0 | — |
| 500 ms | 75 → 75 | 50 / 25 / 0 | 50 / 25 / 0 | 50 / 25 / 0 |
| 1 s | 75 → 75 | 50 / 25 / 0 | 50 / 25 / 0 | 50 / 25 / 0 |
| 16 nodes | 75 → 75 | 5 / 70 / 0 | 0 / 75 / 0 | 5 / 70 / 0 |
| Full caps | 75 → 75 | 50 / 25 / 0 | 50 / 25 / 0 | 50 / 25 / 0 |

The first five rows vary the solver time limit.
The last two use a three-second ceiling. Full caps are **920**,
**1,401** and **950** nodes for `csched007`, `csched008` and
`csched010`. Each problem uses its original cap in all five orders.

At 100 ms and 200 ms, all 75 new points arrived before the limit.
The earlier build had none. At 500 ms, both builds returned points
in every trial. Median time to the first point fell from 128.1 to
108.8 ms. The two private-delay schedules accounted for all 50
improvements in cost, bound and gap. The makespan schedule tied
in all 25 pairs.

The solver allocates parts of the remaining time to different
operations, so the first 100 ms of a three-second run can differ
from a full run with a 100 ms limit. At just 16 nodes the new
search keeps the feasibility pump. Only the reversed `csched010`
changed price, from 576 to 561 in all five pairs. All 75 bounds
tied. Median paired solve time rose 0.36%.

At one second and at the full caps every cost, bound and gap on
the two private-delay models improved. Every makespan result tied.
At one second, median time to the first point fell from 205.5 to
110.0 ms. At full caps the corresponding medians were 405.6 and
109.8 ms. Across all public runs in `finalstarts` the largest point
violation was below `4e-12`. The clock stops at checks inside the
solver. The largest overruns were 1.07 ms and 0.38 ms respectively.
Every first point arrived before the corresponding limit.

### Original order

Each entry gives five-round medians for `4344207` and `bb57e19`.
Times to the first point and to the end of the solve are in milliseconds.

| Limit | Model | Cost | Bound | Gap (%) | Nodes | First point | Solve |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 s | `csched007` | 396 → 362 | 291.00 → 293.00 | 26.52 → 19.06 | 1277 → 1093 | 202.1 → 104.0 | 1000.1 → 1000.1 |
| 1 s | `csched008` | 173 → 173 | 171.00 → 171.00 | 1.16 → 1.16 | 2017 → 2377 | 193.6 → 95.0 | 1000.1 → 1000.1 |
| 1 s | `csched010` | 476 → 436 | 356.00 → 358.00 | 25.21 → 17.89 | 1509 → 745 | 207.8 → 111.0 | 1000.1 → 1000.1 |
| Full caps | `csched007` | 397 → 362 | 291.00 → 293.00 | 26.70 → 19.06 | 920 → 920 | 402.4 → 104.0 | 1012.9 → 897.0 |
| Full caps | `csched008` | 173 → 173 | 171.00 → 171.00 | 1.16 → 1.16 | 1401 → 1401 | 393.9 → 94.6 | 1004.5 → 701.1 |
| Full caps | `csched010` | 479 → 436 | 356.00 → 358.00 | 25.68 → 17.89 | 950 → 950 | 406.2 → 110.8 | 845.2 → 1269.0 |

Median paired solve time at the full caps fell **8.80%** over all
75 pairs. This masks a slowdown on the original `csched010`. At
950 nodes both builds solved 842 LPs in the tree. Median time
spent on them rose from 388 to 1,111 ms. The more expensive search
raised the bound from 356 to 358 and found a better schedule.
At one second it reached a median of 745 nodes, down from 1,509,
and reduced the gap from 25.21% to 17.89%.

### How soon did the solver reach the previous result?

We repeated the two private-delay models at [three smaller caps](results/repair/start-checkpoints.tsv).
Each row compares `4344207` and `bb57e19` at the same cap across
five orders and five rounds. Every point cost less and every gap
narrowed. Both builds reached every cap without a proof.

| Nodes | Table series | Stronger bounds | Tied bounds | Median time before | Median time after | Median paired change |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 128 | `before` | 45 | 5 | 497 ms | 285 ms | −43.91% |
| 256 | `after` | 50 | 0 | 588 ms | 539 ms | −12.80% |
| 460 or 475 | `half` | 50 | 0 | 768 ms | 766 ms | −10.25% |

The 128-node run on `bb57e19` also beat every cost from `4344207`
at the **full** 920 or 950 nodes. Ten bounds improved and 40 tied.
All 50 calls took less time. On the original `csched010`, median
time fell from 845 to 244 ms, cost fell from 479 to 436 and the
bound held at 356. These are separate runs matched by input order
and round. A checkpoint gives an upper limit on the work needed
to reach this quality. We did not time its first occurrence.

To repeat, use the fixed-cap command below with `csched007 csched010`
and add `--node-limit 128`, `--node-limit 256` or `--half`.

## What changed

The [earlier exchange search](regressions.md#trading-start-times-between-jobs)
could spend most of its budget on changes that left the same time
slot overloaded. The new check subtracts the old contribution, adds
the proposed one and skips the exchange if that row still fails.
It handles both signs of the capacity row.

At a fractional root with no incumbent, the solver can now prepare
a schedule while it would otherwise run the feasibility pump. Each
binary choice belongs to exactly one job, the job picks one start,
and only continuous variables carry costs. The projection substitutes
equalities and proposes a set of starts. Once separation finishes,
the stronger root relaxation guides further exchanges. A fixed LP
completes the continuous variables and the solver checks the original
model before accepting an incumbent. The proposal supplies no bound.

Postponing the LP check initially **lost 13 feasible points at two
nodes and six at eight nodes**. The pump could still finish at the
root, while the later LP needed unused nodes. The solver now retains
the pump when fewer than 32 nodes or iterations remain, the allowance
for a neighborhood search. It also falls back to the pump if projection
fails and time remains. All 19 points returned.

For a separate delay cost per job, the solver visits later due dates
first, breaking ties by the number of choices, largest first. It
orders each list by increasing delay cost. Two searches split the
existing 20,000 steps and 20 million units of work evenly. The second
doubles the penalty for delay. Both reuse the same projected matrix.
A shared maximum delay already caps each start, so it gets the entire
budget in one search.

## Isolating each change

Each row below compares adjacent builds on the same inputs.
The [public runs](results/repair/start-candidates.tsv) include both
orders of execution across repeated rounds. A single pair per layout
measures sensitivity to permutations. We use repeated pairs for timing.

| Stage | Earlier build | Later build | Observation |
| --- | --- | --- | --- |
| `filterslots` | `4344207` | `f09b45a` | At the node limits, 17 costs improved, nine tied and one worsened. Two bounds improved and 25 tied. |
| `readypairs` | `f09b45a` | `c858f50` | At 100 ms, verified points rose from 0 to 27 of 27. At fixed nodes all costs and bounds tied. Median paired solve time fell 27.49% and time to the first point fell 73.45%. |
| `rankedstarts` | `c858f50` | `2c9211c` | At fixed nodes all 18 individual-delay costs improved. The nine shared-peak costs tied. Two bounds improved and 25 tied. |

The filter alone raised the `csched010` cost on shuffle `240060`
from 522 to 557. Preparing the schedule also raised the reversed
one-second cost from 564 to 565 in all three pairs. At the same
950-node limit, the two searches reduced those costs to 445 and 443.
Across all nine layouts the `csched010` range narrowed from 451–565
to 443–448. On `csched007` it narrowed from 366–400 to 360–362.

The nine orders were the original, reverse and shuffles `435216`,
`869475`, `721514`, `240060`, `875429`, `112574` and `735249`.
The middle comparison used three rounds on the original, reverse
and `240060`. The 100 ms and one-second limits applied separately
from the three-second ceiling for the fixed node counts.

## Additional permutations

The shared-peak control on shuffle `255590` did not reach 1,401
nodes within three seconds in exploratory runs. We repeated it with
a six-second ceiling (`longpeak`). All three pairs finished at
1,401 nodes, cost 174 and bound 171. The median fell from 3.808 to
3.193 seconds. This order still missed the reference cost of 173.

On twelve more shuffles (`newstarts`), the range on `csched007`
fell from 377–419 to 360–365. On `csched010` it fell from 468–543
to 441–445. These runs used `4344207` and `2c9211c` with the same
node limits and a six-second ceiling. All 24 private-delay costs
improved. All 12 shared-peak costs tied. Three lower bounds improved
and four fell by one, three on `csched007` and one on `csched010`.
Their root bounds after cuts agreed. A trace of shuffle `357320`
reached a depth of 559 before the solver revisited weaker bounds.

### Revisit open branches near the root

After finding a schedule, the solver can resume a cheaper branch
before reaching a leaf. It saves both children of the interrupted
split with their own bounds and the parent basis. The complete set
of open branches still determines the global bound. An integer step
valid only for the global objective never rounds a child bound.

The solver does this for the first 256 nodes when a connected set
of jobs has more than 256 alternatives beyond one choice per job.
Jobs connect through shared rows after equality substitution. A
sibling must have a bound more than one price step lower. In a
screening run, stopping at 128 nodes left one loss on `csched010`.
Continuing throughout the tree more than doubled LP iterations on
some layouts.

At matched limits, `2c9211c` to `5c4fd2b` improved 37 bounds and
gaps across the 63 layout pairs, with 26 ties. All 63 costs tied.
The four losses above disappeared. Median paired solve time rose
14.73% on the first nine layouts (`queuepairs`) and 13.03% on the
other twelve (`queueextra`). These are single runs per layout.

A broader rule applied to all mixed models with a global price
step increased the costs of `pk1` and `tr12-30`. A second trial
counted all choices together. On the 16-shift controls it improved
86 of 108 bounds at 128 nodes, then weakened 39 at 500. Separating
unrelated time windows restored all costs, bounds and proof counts
on 972 pairs over both shift sizes and three budgets.

### Revisit a job after another one moves

An exchange late in the list can free a slot that an earlier job
needed. The solver now repeats the scan while the previous pass
improved the schedule and work remains. It charges every visit to
the same budget. From `9ea7709` to `880677f`, 26 costs fell and 37
tied at the same node limits over all 21 layouts of the three
schedules. All 63 bounds tied. On the original `csched010`, cost
fell from 443 to 436 with a bound of 358. Median paired solve
time changed by +0.10% on the first nine layouts (`exchangepairs`)
and −0.20% on the other twelve (`exchangeextra`).

### Changing the branch order

The [screening runs](results/repair/start-order-tests.tsv) used the
same node caps, a six-second ceiling and up to three concurrent
single-threaded jobs. We compared outcomes and iteration counts
only. Each sample has its own control (`trace+early`) using the
branch order in `bb57e19`. The first three samples cover
`csched007` and `csched010` in seven layouts. Each of the 14
model and layout pairs ran once per setting.

* `switches1-test` and `tighterswitch-test` changed how long to
  reconsider siblings (`limit` in nodes), how many switches to allow
  (`count`), how many nodes to wait (`pause`), how far the global
  price could rise (`raise`) and how far apart bounds had to be
  (`width` in price steps). All 18 alternatives lost at least one
  cost or bound. For example, halving the price threshold strengthened
  five bounds but weakened one in the reversed order.
* `maintain1-test` saved dual weights (`save`), retained their updates
  through primal pivots (`keep`), preserved the parent basis order
  (`order`), reset its weights to one (`unit`) or used approximate
  pricing (`max` and `cheap`). Two approximate runs timed out.
  Saving weights alone kept all results. Restoring the parent order
  with unit weights cut iterations on the original `csched010` from
  91,917 to 83,327. In `maintain-extra` the same rule weakened the
  bound on three of 14 further layouts of that model.

We discarded these changes. The extra layouts bring the total
to 21 per model. The `order` column identifies each permutation.

### Keeping the same branch order

Three changes kept the costs and bounds of `bb57e19` on nine models
at their full caps. We first [counted instructions](results/repair/start-price-instructions.tsv)
with `/usr/bin/time -l` on the release CLI with one solver thread and
up to three concurrent jobs. Each variant ran once per model.
`pricecode` is the control. Skipping zero terms in steepest-edge
updates with guards for nonfinite values (`skipweight`) added 1.96%
to the total and increased the count on all nine models.

The other two variants moved that total by less than 0.2%. We
[timed three alternating pairs](results/repair/start-arithmetic.tsv)
per variant on the three schedules, `neos-4954672-berkel` and
`ic97_potential`, one call at a time. The comparison used the
original model order and three seconds to reach the cap. Every
cost, bound and gap matched across all 30 pairs.

| Trial | Change | Median paired time change | Range of changes in round totals |
| --- | --- | ---: | ---: |
| `packed-forward` | Use the shared index and value offsets of a transposed triangular factor directly. | −0.05% | −0.07% to +0.12% |
| `active-price` | Reuse the active rows when a sparse pivot row touches too many columns to stay sparse. | +0.08% | −0.22% to +0.40% |

We kept the existing code because neither gave a consistent speedup.

## When independent starts can be solved exactly

The same grouping gives a simpler way to solve small components.
In `9ea7709`, the solver substitutes equalities with unit pivots
and keeps projected upper bounds whose coefficients are nonnegative.
It enumerates the starts in each connected group, skipping a plan
as soon as it exceeds a limit or cannot beat the lowest price so
far. Independent groups add their minimum costs for individual
delays. For a shared peak, the largest group minimum sets the price.

This gives a lower bound. Omitted inequalities may exclude a plan.
The solver accepts a proof only if the combined plan satisfies every
original row and variable bound at zero tolerance, and its objective
including the offset matches the bound. Unsupported input, excessive
work, cancellation or a failed check leaves the ordinary search in
charge. This presolve argument has no separate Lean proof.

All finite input bounds and coefficients used here must be integers
of magnitude at most 65,536. The same cap applies to each substituted
coefficient and offset. A row sums at most 20,000 products of those
integers, below `2^47` even with its original side, so binary64
represents each intermediate integer exactly. The enumeration stops
at 16,384 plans per group and shares a work limit across groups.

### Generated schedules

Each job has four legal start times. A shift has five to seven jobs.
The reference enumerates their start tuples and checks the load at
every start. Multi-shift instances use the same capacity over disjoint
time intervals. Moving due dates with start times preserves the cost
in each shift. We independently checked the larger samples and all
486 additional layouts with HiGHS at zero relative gap.

The [paired observations](results/repair/start-projections.tsv)
compare `5c4fd2b` with `9ea7709`. Each count includes the original,
reversed and shuffled orders. The last column gives the change in
median paired solve time at a 500-node cap, including early exits.

| Sample | Layouts | Proofs at one node | Proofs by 500 nodes | Time at 500 |
| --- | ---: | ---: | ---: | ---: |
| Single shifts, `proja` | 216 | 2 → 216 | 216 → 216 | −87.96% |
| Single shifts, `projb` | 432 | 23 → 432 | 432 → 432 | −87.40% |
| Four shifts, `projc` | 72 | 0 → 72 | 70 → 72 | −95.07% |
| Four shifts, `proje` | 144 | 0 → 144 | 138 → 144 | −94.32% |
| Sixteen shifts, `projf` | 36 | 0 → 36 | 0 → 36 | −97.98% |
| Sixteen shifts, `projg` | 72 | 0 → 72 | 0 → 72 | −98.02% |
| Fresh single and four shifts, `projh` | 432 | 8 → 432 | 425 → 432 | −91.85% |
| Fresh sixteen shifts, `proji` | 54 | 0 → 54 | 2 → 54 | −98.01% |

The first six rows informed development. On the last two, all 486
fresh costs were proved before branching, up from eight first-node
proofs and 427 proofs by 500 nodes. Across all budgets every
reported cost and lower bound improved or tied.

### A connected control

In the `machine` suite, all 11–13 jobs compete for one resource and
can start anywhere that fits. Their durations fill the horizon, so a
dynamic program can price every permutation by the subset of jobs
remaining. Each model has more than 256 alternatives and exceeds
the limit for small-group enumeration. HiGHS agreed on all 72
layouts. Between `2c9211c` and `9ea7709`, both builds proved 71 at
128 nodes and all 72 by 256. At 500 nodes the total fell from 1,670
to 1,620 nodes. Median paired time rose 0.40%.

Repeating exchanges (`880677f`) kept those proof counts, costs
and bounds while reducing the 500-node total to 1,614. Time changed
by +0.07%.

### Sharing one pricing rule

`bb57e19` uses the same sum or maximum to rank start proposals and
to combine exact group costs. Against `880677f`, it preserved costs,
bounds and proof counts in all 1,197 pairs. The [generated results](results/repair/start-projections.tsv)
repeat the two fresh panels (`flath` and `flati`, 972 pairs) and the
machine controls (`flatmachine`, 216 pairs). The [public results](results/repair/start-candidates.tsv)
add nine pairs at the fixed limits on the original, reversed and
`240060` orders (`flatstarts`).

## Repeating the comparisons

Use the [release builds and cached inputs](hillclimb.md#repeating-the-compact-comparison)
with one CPU thread and tolerance `1e-8`. For the original order at
matched work and then one second, run

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --names csched007 csched008 csched010 --seconds 3 --rounds 5
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --names csched007 csched008 csched010 --seconds 1 --rounds 5 \
  --node-limit 1000000000
```

Repeat with `--order reverse` or the shuffle seed. The extra twelve
orders used `837245`, `255590`, `743402`, `712359`, `456839`, `783751`,
`915763`, `608138`, `824256`, `456123`, `357320` and `674188`.
Use `--seconds 6` for that group. The public file labels each pair
`baseline` and `jkopt`. The generated tables label them `0` and `1`.

For example, to repeat the fresh 16-shift test, use

```sh
mise exec -- uv run --no-project scripts/check_start_choices.py \
  "$before" "$after" --suite long --seed 770456 --count 18 \
  --orders original reverse 310633 --nodes 1 500 --rounds 1
```

The generator uses a one-second ceiling. The `balances` and `direct`
suites use different equations for the same load. The `peak` suite
charges only the largest individual delay. Each row below specifies
consecutive seeds, the additional order and the node limits. All
generated samples use one pair per order and limit.

| Stage | Suites | First seed | Count per suite | Shuffle | Node limits |
| --- | --- | ---: | ---: | ---: | --- |
| `proja` | balances, direct, peak | 527031 | 24 | 297114 | 1, 2, 8, 16, 500 |
| `projb` | balances, direct, peak | 187415 | 48 | 825351 | 1, 2, 8, 16, 500 |
| `projc` | shifts | 334511 | 24 | 617529 | 1, 33, 128, 500 |
| `proje` | shifts | 635181 | 48 | 314713 | 1, 33, 128, 500 |
| `projf` | long | 274136 | 12 | 591873 | 1, 128, 256, 500 |
| `projg` | long | 358254 | 24 | 938725 | 1, 128, 256, 500 |
| `projh` | balances, direct, peak, shifts | 861259 | 36 | 347784 | 1, 500 |
| `proji` | long | 770456 | 18 | 310633 | 1, 500 |
| `allmachine`, `machineagain` | machine | 192447 | 24 | 718275 | 128, 256, 500 |

### Reading the intermediate trials

The [repair controls](results/repair/start-repairs.tsv) record the
cost of each individual change. `quotabase` compares `6c165f0`
with `4344207`, which shares the binary-domain check for disjoint
groups. `firstslot` compares `4344207` with `f09b45a`. Both use the
first 12 seeds of `proja` at 1, 16 and 500 nodes. All 324 pairs per
change kept costs, bounds and proof counts.

On the `proja` panel, `prepared` is the rejected trial without the
32-call budget check. `readyplans` compares `f09b45a` with `c858f50`
and `ranksmall` compares `c858f50` with `2c9211c`. The `rankfresh`
comparison uses `4344207` and `2c9211c` on `projb`.

In the [branch controls](results/repair/start-queues.tsv), `trials4`
and `fresh4` use `4344207` and `2c9211c`. Those four-shift samples
raised the proof count from 207 to 208 at 500 nodes, but reversed
seed `635191` cost 42 instead of 41 at 33 and 128 nodes. Exact
projection subsequently closed it before branching.

The rest use `2c9211c` as the earlier build except `machineagain`.
`trialsQ` and `freshQ` apply the rejected general branch rule.
`trials16` and `fresh16` count all alternatives together. `shiftLinked`,
`freshShiftLinked`, `localLinked` and `freshLinked` compare against
`5c4fd2b` on the same samples. The four-shift tests use `projc` and
`proje`, the 16-shift tests `projf` and `projg`, all omitting the
one-node limit. The machine comparison uses `2c9211c` and `9ea7709`
in `allmachine`, then `9ea7709` and `880677f` in `machineagain`.
