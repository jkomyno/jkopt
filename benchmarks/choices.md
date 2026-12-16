# Repairing choices through continuous equalities

On [88 difficult development inputs](results/choices-development.tsv)
at one second, `3ffb028` returned **30 feasible points** against 27
for `14aee64`. Both builds proved two results. All 27 shared costs
tied. Three bounds improved, four weakened and 81 tied. Median peak
RSS rose from 29.8 to 30.4 MiB. Both builds used one CPU thread,
release mode with `direct` and tolerance 1e-8 on the same Apple M1 Pro.
Other jobs shared the host. All exported points passed independent
checks against the input files.

## Four solvers on 72 compact models

The [one-second replay](results/choices-four.tsv) follows the
[compact comparison protocol](compact.md#reproduction). This sample
includes development inputs and is restricted by the Gurobi license.
It overlaps the 88-model set above.

| Solver | Unflagged points | Accepted proofs | Median gap |
| --- | ---: | ---: | ---: |
| jkopt | 60 | 16 | 10.4% |
| Gurobi 14.0.0 | 57 | 21 | 2.5% |
| HiGHS 1.16.1 | 53 | 12 | 13.3% |
| SCIP 10.0 | 52 | 13 | 14.1% |

The medians cover different sets of models. On shared finite results,
the following counts give jkopt wins, ties and losses in that order.

| Opponent | Objective | Bound | Gap |
| --- | ---: | ---: | ---: |
| Gurobi | 6 / 19 / 31 | 11 / 19 / 35 | 8 / 12 / 36 |
| HiGHS | 21 / 14 / 17 | 22 / 15 / 27 | 23 / 6 / 23 |
| SCIP | 29 / 15 / 7 | 18 / 18 / 27 | 27 / 9 / 15 |

The [supportcase26 audit](milp-23.md#why-the-official-audit-fails)
still rejects jkopt's bound. That row remains in the output and is
excluded from the point, proof and paired counts.

## Which models changed?

The three new points belong to the same scheduling family. Two guided
development. The third, `csched010`, came from the holdout manifest.
At one second, the earlier [four-way comparison](results/compact-four.tsv)
recorded no points from any of the four solvers on these three inputs.

| Model | First point in seconds | Final cost | Reference |
| --- | ---: | ---: | ---: |
| csched007 | 0.201 | 533 | 351 |
| csched008 | 0.189 | 188 | 173 |
| csched010 | 0.214 | 659 | 408 |

The costs remain above the references. The [row-order replay](results/choices-order.tsv)
used a one-second limit, 2,000 nodes, 200,000 iterations and four orders
per model. These were the original order, reverse and shuffles seeded
with 7349 and 197. The baseline found zero points in 12 runs and the
new build found 12. The checker always used the original rows. The
[initial repair](results/choices-initial.tsv) also found 12. Guiding
subsequent swaps toward the root LP improved eight costs and tied four
in these runs. Each run has its own search budget, so a cost can differ
from the table above.

## How it works

When disjoint exactly-one rows cover every binary decision, each
group contributes one selected column. If an equality has only one
unresolved continuous variable, write that variable as an affine
function of the switches. Its bounds now constrain the choices. Repeat
until no further variables resolve or the work budget runs out.

The solver stores the resulting sparse rows contiguously and transposes
them once. A swap then touches only the projected rows incident to its
two columns. The search raises the weight of repeatedly violated rows.
After finding a feasible projection, it tries moves toward the LP solution
that preserve those bounds. The projected rows can omit constraints.
The original LP completes the continuous variables for each proposal,
and the solver keeps the cheaper verified point. A failed search cannot
prune a node.

## Generated assignments

[The generator](../scripts/compare_assignment.py) plants a feasible
assignment of 36 choices, each with eight alternatives. Each alternative
changes five of 52 resource loads. Odd seeds include negative loads.
The objective is constant, so a verified point closes the problem.
At each half-width, the same 24 seeds define the coefficients and
the planted load is the center of the allowable interval.

| Half-width | Before | After |
| --- | ---: | ---: |
| 3 | 0 | 0 |
| 4 | 4 | 19 |
| 5 | 8 | 24 |
| 6 | 14 | 24 |

The [250 ms runs](results/choices-generated.tsv) retained every previous
solve. These artificial problems measure the cost of obtaining a feasible
assignment. They do not measure progress on dual bounds or general MIPLIB
performance. Reproduce with the two release executables.

```sh
uv run scripts/compare_assignment.py /path/to/14aee64 /path/to/3ffb028
```
