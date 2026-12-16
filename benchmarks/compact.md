# Compact MILP comparison

## One second on 72 models

The [four-solver sweep](results/compact-four.tsv) compares `14aee64`
with three local reference solvers. Gurobi and jkopt each returned
57 unflagged points. Gurobi proved five more results and had the
better objective on 30 of 56 shared points.

| Solver | Points | Accepted proofs | Median gap | Median peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Gurobi 14.0.0 | 57 | 21 | 2.4% | 57.5 MiB |
| jkopt | 57 | 16 | 9.0% | 10.1 MiB |
| SCIP 10.0 | 52 | 13 | 13.4% | 83.1 MiB |
| HiGHS 1.16.1 | 52 | 12 | 13.8% | 67.3 MiB |

Median gaps use each solver's own finite samples. The next table
compares only models where both solvers reported the relevant value.
Each cell lists jkopt wins, ties and losses in that order.

| Opponent | Objective | Bound | Gap |
| --- | ---: | ---: | ---: |
| Gurobi | 7 / 19 / 30 | 11 / 19 / 35 | 9 / 12 / 35 |
| SCIP | 30 / 14 / 7 | 17 / 18 / 27 | 26 / 9 / 15 |
| HiGHS | 21 / 13 / 17 | 21 / 15 / 27 | 22 / 6 / 23 |

The first 38 inputs come from the MIPLIB manifest and guided development.
Gurobi and jkopt each closed six of them. All five additional Gurobi
proofs in the aggregate came from the other 34 inputs, where it proved
15 to jkopt's ten. The sample is too small and size-restricted to
establish a ranking across MIPLIB.

## Search changes

Strong branching already pays for trial LPs. The solver now retains a
rounded trial point when the original model accepts it, including trials
on variables it never branches on. A verified child bound can also rule
out improving on the incumbent. Probe estimates never establish a cutoff.

Mixed binary models can now improve a point found before the root LP.
Local branching counts only switch changes and leaves continuous bounds
alone. A new search before RINS starts at the integer column furthest
from its LP value. It follows rows of at most 64 entries, using the
simplex column index and the node's sparse rows. The queue holds at
most 96 column indices. Other integers stay at their incumbent values
and continuous variables remain free. Each of the first three searches
can spend at most 48 nodes and 5% of the remaining time. Only points
checked against the full problem can return from these searches.

These limits bound the work and avoid a second transpose. The runs
measure CPU solver performance. They provide no hardware cache counters
or GPU measurements.

## Paired replays

On the [38 compact MIPLIB models](results/compact-paired.tsv), both builds
returned 33 unflagged points and six accepted proofs at one second. Among
shared objectives, 12 improved, 14 tied and seven worsened. Nine shared
bounds improved, 23 tied and four worsened. The baseline uses the solver
from `8be40d9` and the new build uses `14aee64`.

| Model | Before | After |
| --- | ---: | ---: |
| ran14x18-disj-8 | 6051 | 3957 |
| neos17 | 0.3483 | 0.2317 |
| graphdraw-domain | 30111 | 29747 |
| ic97_potential | 4321 | 4179 |
| mad | 0.3284 | 0.4898 |
| bppc4-08 | 59 | 61 |

A [second comparison](results/compact-nodes.tsv) capped both builds at
1,200 nodes, 100,000 iterations and three seconds. Four models hit time
limits on both builds. The strict runner stops at the first discrepancy,
so this comparison omitted `supportcase26`. Across the remaining 37
models, nine costs improved and seven worsened. Five bounds improved
and six worsened. At the node cap `neos-911970` regressed from 73.41 to
126.54 despite improving at one second.

[Three alternating trials](results/compact-local.tsv) isolate mixed local
branching from the graph search. They compare `32469e9` with `b81400e`
at 1,000 nodes, 200,000 iterations and four seconds. All three reduced
`ran14x18-disj-8` from 6051 to 4051 and `neos17` from 0.3483 to 0.2320.
The other five costs tied.

Both builds found nine points and no proofs on the [20 difficult
models](results/compact-difficult.tsv) at two seconds. One shared cost
improved and one worsened. On the [24 transfer models](results/compact-transfer.tsv)
both found 19 points and three proofs. Four costs improved, one worsened,
two bounds improved and seven weakened. These sets overlap the compact
sample. Their counts cannot be added.

[Shuffling the constraint rows](results/compact-shuffled.tsv) with seed
7349 under the same 1,200-node limits yielded seven better costs and
six worse ones. Each point was checked on the original input. The gains
on `neos17` and `ran14x18-disj-8` survived, as did the regressions on
`bppc4-08` and `neos-911970`. The latter again differed by over 50 units.

## Five seconds on seven selected problems

The [five-second replay](results/compact-five.tsv) focuses on seven
models with large gaps or missing points in earlier experiments. Gurobi
and HiGHS both beat jkopt on all five shared objectives. Each proved
`neos17`. Gurobi alone found a point on `csched008` and none found
one on `csched007`. On `neos-4338804-snowy`, jkopt still returned
4283 while Gurobi reached 1489. On `neos-4954672-berkel`, jkopt
improved to 4,590,675 and Gurobi reached 2,662,718. These are separate
runs with different time budgets. The local search can follow a
different path when more time is available.

## Reproduction

The four-way comparison used a local size-limited Gurobi license. The
sample consists of cached inputs with at most 2,000 distinct columns and
2,000 constraint rows across five manifests. This selects small inputs,
including models used during development. The results describe one run
per solver on a shared Apple M1 Pro. Other tests and builds ran on the
same machine. Timing differences can change the number of nodes explored.

Each process used one solver thread and a tolerance of 1e-8. Solver order
rotates by manifest index. Solve times exclude parsing. Wall times include
process startup, parsing and export. The reference workers run in Python,
so peak RSS includes interpreter and binding costs. A proof counts only
when an optimal or infeasible status passes the reference checks within
the solver budget. Points include timed-out incumbents. The runner checks
the exported points of jkopt and Gurobi against the original rows. For
HiGHS and SCIP it audits reported costs and bounds. Comparisons use
shared finite, unflagged results and relative and absolute tolerances
of 1e-8.

The [supportcase26 discrepancy](milp-23.md#why-the-official-audit-fails)
remains in the data. The reference check rejects jkopt's bound. Its
point and proof are excluded from the counts and paired comparisons.

```sh
mise exec -- cargo build --locked --release --features direct
for set in miplib holdout unseen transfer difficult; do
  set -- $(awk -v set="$set" '$1 == set { print $2 }' benchmarks/results/compact-four.tsv | sort -u)
  uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt \
    --manifest "benchmarks/$set.tsv" --solvers highs scip gurobi \
    --seconds 1 --names "$@" > "/tmp/jkopt-$set.tsv"
done
```
