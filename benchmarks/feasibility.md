# Finding a first feasible point

## Results after limiting unsuccessful dives

The final comparison uses `478f02d` before the work and `8be40d9`
after it. Each row represents a separate paired replay. All new
incumbents passed independent checks. The new build retained every
model previously covered in each pair.

| Sample and time per model | Feasible before | Feasible after | Proofs per build |
| --- | ---: | ---: | ---: |
| [88 development models, 1 second](results/backtrack-development.tsv) | 10 | **27** | 2 |
| [24 transfer models, 2 seconds](results/backtrack-transfer.tsv) | 18 | **19** | 3 |
| [20 outside the easy list, 2 seconds](results/backtrack-difficult.tsv) | 7 | **9** | 0 |

On the 88, median peak memory was 29.9 and 29.8 MiB respectively. Of ten
shared costs, eight tied and two worsened (`leo1` and
`neos-3083819-nubu`). Seven dual bounds weakened and
81 tied. On the 24, two shared costs worsened and 16 tied. On the 20,
all seven shared costs tied. Baseline coverage on the 88 ranged from
eight to ten across replays
on this shared machine. These samples have now guided development.
See the [initial difficult comparison](difficult.md) for results on
previously unused models.

The [row-order test after endpoint repair](results/repair-order.tsv) repeats the
four permutations against `71a1ac7`. Early coverage rose from
13, 13, 12 and 12 to 15, 15, 14 and 14. Including the original
order, 13 models succeeded in all five orders. The chronological
comparisons below isolate the individual changes.

The CPU implementation reuses a sparse column index and packs the
fields read together during repair. The [Metal measurements](repair-locality.md)
cover independent batches of proposed points. The GPU does not run
the propagation search.

## Initial comparison

On 88 difficult mixed-integer models, reversible propagation raised
one-second solution coverage from **9 to 19**. On a fresh sample of
24 models it raised coverage from **13 to 16** under a one-iteration
limit. At two seconds both builds had found 18 solutions on that sample.
The main gain was getting a feasible point sooner.

| Sample | Limits | Baseline | With propagation |
| --- | --- | ---: | ---: |
| 88 development models | [1 node and 1 iteration](results/propagation-early.tsv) | 0 | 10 |
| Same 88 | [1 second](results/propagation-1s.tsv) | 9 | 19 |
| 24 fresh models | [1 node and 1 iteration](results/transfer-early.tsv) | 13 | 16 |
| Same 24 | [2 seconds](results/transfer-2s.tsv) | 18 | 18 |

Counts include feasible points on unfinished searches. The harness
checked exports independently. Both builds proved two results in one
second on the 88 and three in two seconds on the 24. The early runs
also had a one-second cap. Setup and the initial primal heuristics
can run before the first LP iteration.

## Search

A failed sequence of single moves leaves a column index of the
constraint matrix available. The next search reuses it and starts
from the original bounds. A change to a variable updates the minimum,
maximum and current activity of each incident row. Only those rows
enter the propagation queue. Their slacks limit how far each variable
can move from its endpoints. Integer intervals round inward.

If a violation remains, the search ranks changes to that row by
their effect on neighboring rows. It tries the cheapest repair and
saves the opposite integer interval. On a conflict it undoes changes
since that decision and tries the other side. The undo log keeps
one interval per changed variable per decision. At 65,536 entries
after propagation it drops older alternatives and keeps the current
domains. Continuous repairs are
tentative. All state belongs to this heuristic. Only points checked
against the original model can become incumbents. A failed search
cannot prove infeasibility or remove a branch.

## Transfer and limitations

The 88 were selected before this comparison. We used the optimal-reference
models without a point at timeout in the project development, project
holdout and switch replays, with compressed archives up to 1,500,000
bytes. Those historical runs used different time limits. Both builds
in each comparison here had identical limits.

We froze [24 previously unused models](transfer.tsv) before tuning.
We followed the [selection procedure](holdout.md#selection) with salt
`jkopt-feasibility-2026-12-16`, a 512 KiB compressed cap, and exclusions
for tracked names and existing benchmark archives. The compact sample
contains 23 models with known optima and one infeasible model.

The three additional early points were on `neos-3610040-iskar`,
`qnet1` and `f2gap401600`. In the two-second run, first point times
fell from 12.1 to 0.32 ms, 154 to 1.03 ms and 9.15 to 8.23 ms
respectively. These are individual observations on a shared machine.
At two seconds 16 shared costs tied and two worsened. On `qnet1`
the cost rose from 16,144.06 to 16,172.22. On `cvs08r139-94`
it rose from -95 to -83.

The first transfer test preceded the limit on undo history. After
adding that limit, the [early replay](results/transfer-window-early.tsv)
and the [two-second replay](results/transfer-window-2s.tsv) retained
the same coverage. At two seconds, 16 costs tied, one improved and
one worsened. On the 88 development models the table uses the final
version. It retained every baseline point at one second, improved
three shared costs and tied six. Four dual bounds improved, seven
weakened and 77 tied. No export failed the independent checks.

There is a time cost to unsuccessful dives. With the one-iteration
limit median solve time rose from 11.58 to 23.37 ms on the 88 and
from 5.80 to 6.11 ms on the 24. The search uses finite variable
bounds and the existing sparse walk limits of 100,000 rows, 100,000
columns and 500,000 entries. The [locality measurements](repair-locality.md)
cover the CPU walk and an independent GPU experiment.

## Reproduction

Use single-threaded release binaries built with the direct feature.
The baseline is `478f02d` and the bounded version is `96e1fc2`.
The wall-clock results are single paired runs. Repeat for timing
comparisons. The transfer set is now a regression sample.

```sh
uv run scripts/select_holdout.py --restore benchmarks/transfer.tsv
uv run scripts/compare_miplib_root.py ./before ./after --manifest benchmarks/transfer.tsv \
  --nodes 1 --iterations 1 --seconds 1 --names $(tail -n +2 benchmarks/transfer.tsv | cut -f1)
uv run scripts/compare_miplib.py ./after --baseline ./before --manifest benchmarks/transfer.tsv --seconds 2
```

## Skipping rows with slack

At `97f74f8` each row caches an upper bound on the largest movement
of any one term, the maximum of `abs(a[j]) * (hi[j] - lo[j])`.
When both row slacks cover that movement, propagation cannot exclude
an endpoint. We skip the coefficient scan. Shrinking a domain keeps
the cached upper bound valid. Rollback raises it as needed.

The early comparison isolates this optimization against `96e1fc2`.
The timed runs repeat the full comparison against `478f02d`.

| Sample | Limits | Before | After |
| --- | --- | ---: | ---: |
| 88 development models | [1 node and 1 iteration](results/slack-early.tsv) | 10 | 15 |
| Same 88 | [1 second](results/slack-1s.tsv) | 8 | 23 |
| 24 transfer models | [1 node and 1 iteration](results/slack-transfer-early.tsv) | 16 | 17 |
| Same 24 | [2 seconds](results/slack-transfer-2s.tsv) | 18 | 19 |

All exported points passed the independent checks. Median early
solve time on the 88 was 24.11 ms before and 23.29 ms after.
The one-second baseline missed `neos-3083819-nubu`, which took
0.89 seconds to find in the earlier run. The new build found it
under the one-iteration limit. All eight shared costs tied. Five
bounds improved and eight weakened. Both builds proved two results.

On the transfer replay, `neos-1593097` gained a solution at 23,888
in 17 ms. At two seconds, 17 shared costs tied and `qnet1` worsened.
Three bounds improved and three weakened. Both builds proved three
results. The transfer models have now been used several times.

### Sensitivity to row order

We changed only E, G and L declarations within the MPS ROWS section
of the 88 models. We reversed their sequence, then independently
shuffled the original sequence with Python `random.Random(seed).shuffle`
for seeds 1, 2 and 3. We kept column order fixed. The early limits
were unchanged. We checked each point against the original file.

In [352 trials](results/slack-order.tsv) the reversed order yielded
nine points and the shuffles yielded eight, seven and seven. Seven
models succeeded in every order including the original. This is a
material sensitivity to input order. The 15 early points in the
original order overstate how often the heuristic can recover a point
from another representation of the same model.

## Retrying with short rows first

After an unsuccessful dive, `71a1ac7` starts again from the original
intervals. It sorts row indices by the number of entries, then by
the first and last column. This gives priority to rows with few
variables and groups similar column ranges. Both passes share the
column index and the same deadline. The first can spend four million
work units and the second two million. Dividing the original four
million equally lost one early point on each sample.

The [paired early comparison](results/order-early.tsv) against
`97f74f8` tests the retry alone. We also [repeated the permutations](results/order-permutations.tsv)
with both builds. Each count is out of 88 models.

| Row order | Single pass | With retry |
| --- | ---: | ---: |
| Original | 15 | 16 |
| Reverse | 9 | 13 |
| Shuffle 1 | 8 | 13 |
| Shuffle 2 | 7 | 12 |
| Shuffle 3 | 7 | 12 |
| Succeeded in all five orders | 7 | 12 |

The retry preserved every successful input from the single pass. Three of the five additional
models that succeeded in every order are related drayage problems.
The input permutations measure robustness within a model. They do
not increase the number of distinct models tested.

Median early time rose from 24.39 to 29.36 ms on the 88. On the
[transfer replay](results/order-transfer-early.tsv) coverage rose
from 17 to 18 and median time rose from 5.72 to 6.24 ms. To rerun
an order, add `--row-order reverse` or `--row-order 1` to the root
comparison command above. Exports are verified on the original MPS.

In the [one-second replay](results/order-1s.tsv) against the original
`478f02d` baseline, coverage rose from **9 to 24** on the 88.
All nine remained covered. Seven shared costs tied, one improved and
one worsened. One dual bound improved, ten weakened and 77 tied.
Both builds proved two results. The [two-second transfer replay](results/order-transfer-2s.tsv)
rose from **18 to 19** with three proofs each. Shared costs tied on
16 models, improved on one and worsened on one. No export failed
the independent audit.

## Improving the first solution

At `22d1402`, a point from propagation enters the same exchange
search as a point from the repair walk. We reuse the column index
and learned penalties. We reset activities and the list of violated
rows. The original candidate is available immediately if cancelled.
A replacement has to improve cost and pass a fresh feasibility check.

We compared against `71a1ac7` on all 88 development, 24 transfer
and [20 difficult models](difficult.md). This is a replay. Under
the [one-iteration limit](results/polish-early.tsv) both versions
found the same 41 points by model. Seven costs improved and 34 tied
within tolerance. On these 41 models, median solve time including
polishing rose from 11.4 to 16.2 ms. Three improvements were on
related drayage problems, where costs fell by 79–85%.

We repeated [those 41 models at one second](results/polish-1s.tsv).
Six costs improved and 35 tied. Four bounds improved, three weakened
and 34 tied. Both builds proved two results. No exported point failed
the independent audit. This subset measures solution quality on
models where a point was already available.

## Continuous endpoints

Computing a singleton interval from opposite ends of a box can
give a lower endpoint larger than its upper endpoint. For example,
in binary64, `1 - (1 - 0.3)` exceeds `0.3`. We now try the midpoint
projected onto the previous interval when the discrepancy contributes
at most 1e-8 to the row. This applies only to continuous variables
inside the heuristic. The original feasibility and integer checks
still decide whether to accept the point.

In a [paired replay](results/endpoint-early.tsv) against `22d1402`,
coverage under the one-iteration limit rose from 16 to 19 on the
88, stayed at 18 on the 24 and rose from seven to eight on the 20.
One shared cost worsened on `neos-827175`. The table shows all four
additional solutions. We repeated the exports and [recomputed row
residuals](results/endpoint-exact.tsv) with exact rational arithmetic
on the parsed binary64 data using `scripts/check_milp.py --point`.

| Model | Objective | Known optimum | Largest violation |
| --- | ---: | ---: | ---: |
| app1-1 | 0 | −3 | 5.56e-17 |
| app1-2 | −41 | −41 | 5.56e-17 |
| satellites2-60-fs | 136 | −19.0000000001 | 2.04e-10 |
| stoch-vrpvrp-s5v2c8vrp-v2c8i | 596 | 330 | 1.67e-16 |

The cost on `app1-2` matched the reference in 49 ms. The lower
bound was −266. The search did not prove optimality.

We also compared `2060611` with `478f02d` under the normal timed
limits. Coverage was 10 to 27 on the [88](results/repair-1s.tsv),
18 to 19 on the [24](results/repair-transfer-2s.tsv), and 7 to 9
on the [20](results/repair-difficult-2s.tsv). On the 88, two bounds
improved and ten weakened.

## Repeating the regressions

We selected all 11 models where `2060611` had a weaker bound or
worse incumbent than `478f02d` in the one-second comparison.
[Four more paired trials](results/repair-regressions.tsv) alternated
which binary ran first. We compared costs and bounds with relative
and absolute tolerances of 1e-8. These are selected regressions.
The frequencies below do not estimate performance on the entire set.

* Bounds were weaker in all four repeats on `blp-ic98`, `leo2` and
  `unitcal_7`. They were weaker in three repeats on `atlanta-ip`,
  `blp-ar98`, `leo1`, `ns1830653` and `tbfp-network`. They weakened
  twice on `csched010` and tied four times on `dano3_5`.
* The cost on `leo1` improved twice and worsened twice. On
  `neos-3083819-nubu` the first point arrived at 24 ms instead of
  832–887 ms. However, the new build finished at 6,342,269 in all
  four trials. The baseline reached 6,320,671 or 6,324,947.

## Limiting unsuccessful dives

At `8be40d9`, a dive returns after 32 dead ends without reaching
a new maximum decision depth. Reaching a deeper decision resets
the counter. This limits work in the heuristic and leaves time for
the second row order or LP solve. It has no bearing on whether a
branch can be pruned.

Against `2060611`, [four alternating early trials](results/backtrack-early.tsv)
on each of the 88 retained all 19 early points at identical costs.
The [four permuted orders](results/backtrack-order.tsv) also retained
every early point and cost.

We took the median solve time per model and build. The sum fell
from 2.84 to 2.32 seconds (18%). The median across models fell from
29.66 to 19.09 ms (36%). Savings were concentrated. Only 53 of the
88 had a lower median and the median per-model time ratio was 0.997.
For example, `bnatt400` took 9.0 ms instead of 46.7 and
`supportcase4` took 13.0 instead of 44.8.

We [repeated the 11 regressions](results/backtrack-repeat.tsv)
with four paired trials per model against `2060611`. The bound
improved on `csched010` and `ns1830653` in all four trials.
On `blp-ic98` and `leo2` the bounds tied across all four.
On `atlanta-ip` the bound weakened three times and improved once.
All shared objectives tied. That leaves the cost regression on
`neos-3083819-nubu` unresolved.
