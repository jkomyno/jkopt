# Finding a first feasible point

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
