Archived from an untracked scratch note, `m98/evidence.md` (2026-12-16).

# Compact MILP comparison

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

On the [38 compact MIPLIB models](../../../../benchmarks/results/compact-paired.tsv), both builds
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

A [second comparison](../../../../benchmarks/results/compact-nodes.tsv) capped both builds at
1,200 nodes, 100,000 iterations and three seconds. Four models hit time
limits on both builds. The strict runner stops at the first discrepancy,
so this comparison omitted `supportcase26`. Across the remaining 37
models, nine costs improved and seven worsened. Five bounds improved
and six worsened. At the node cap `neos-911970` regressed from 73.41 to
126.54 despite improving at one second.

[Three alternating trials](../../../../benchmarks/results/compact-local.tsv) isolate mixed local
branching from the graph search. They compare `32469e9` with `b81400e`
at 1,000 nodes, 200,000 iterations and four seconds. All three reduced
`ran14x18-disj-8` from 6051 to 4051 and `neos17` from 0.3483 to 0.2320.
The other five costs tied.

Both builds found nine points and no proofs on the [20 difficult
models](../../../../benchmarks/results/compact-difficult.tsv) at two seconds. One shared cost
improved and one worsened. On the [24 transfer models](../../../../benchmarks/results/compact-transfer.tsv)
both found 19 points and three proofs. Four costs improved, one worsened,
two bounds improved and seven weakened. These sets overlap the compact
sample. Their counts cannot be added.

[Shuffling the constraint rows](../../../../benchmarks/results/compact-shuffled.tsv) with seed
7349 under the same 1,200-node limits yielded seven better costs and
six worse ones. Each point was checked on the original input. The gains
on `neos17` and `ran14x18-disj-8` survived, as did the regressions on
`bppc4-08` and `neos-911970`. The latter again differed by over 50 units.
