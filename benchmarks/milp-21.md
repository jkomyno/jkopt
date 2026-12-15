# Odd-cycle cuts at the MILP root

The [separator](../src/pdlp/milp/odd_cycle.rs) closed the root gap on
four small vertex cover models. The MIPLIB comparison gives no evidence
of a general improvement.

## Vertex cover

Minimize the sum of the binary variables on three disjoint cycles of
equal length. Every edge `(i, j)` requires `0.5 xᵢ + 0.5 xⱼ ≥ 0.5`.
The LP sets each variable to one half. A cycle of length `2k + 1`
needs at least `k + 1` vertices, and alternating choices attain that bound.

| Cycle length | Optimum | Nodes before | Nodes after | Iterations before | Iterations after |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6 | 28 | 2 | 36 | 12 |
| 5 | 9 | 28 | 2 | 42 | 18 |
| 7 | 12 | 33 | 2 | 146 | 24 |
| 9 | 15 | 33 | 2 | 181 | 30 |

Each count was identical across five runs per build with alternating
order, one thread and a 512-node limit. Both builds proved each optimum
with zero reported violation. The two nodes count the first LP and one
reoptimization. The [triangle regression](../src/pdlp/milp/branching.rs)
requires the proof under that budget. The [mixed pentagon](../src/pdlp/milp/mir.rs)
also checks a complemented choice and a continuous variable.

## MIPLIB

The [paired runs](results/odd-cycle-tree.tsv) compare `b0dcdd5` with
the odd-cycle change on the 51 models in [branch-tree.tsv](results/branch-tree.tsv).
Both builds used release mode with `direct`, one solver thread, tolerance
`1e-8`, 256 nodes, one million iterations and two seconds. The comparison
script checked bounds against the manifest and verified all 60 returned
points. No check failed.

Both builds hit the node limit on 49 models. On 45 of those pairs the
objective, bound and iteration count matched. The other four reached
different iteration counts. The new bound improved on `leo1` and
`neos-3627168-kasai`. On `n5-3` the incumbent improved from 12,543 to
12,028 while the bound fell from 6,581 to 6,513. On `beasleyC3` only
the iteration count changed. Both builds timed out on `30n20b8` and
`rococoC10-001000`.

The solver gives root cuts one fifth of the time limit. Concurrent
Rust checks could affect how many rounds fit into 400 ms. In a
[repeat comparison](results/odd-cycle-repeat.tsv) with ten seconds
per solve, all four changed models gave identical objectives, bounds
and iteration counts across both builds in all five trials. The
two-second differences cannot establish a gain or regression from
the new cuts.

To reproduce with the cached MIPLIB archives, set `before` and `after`
to the two release binaries built with `--features direct`.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 256 \
  --iterations 1000000 --seconds 2 \
  --names $(tail -n +2 benchmarks/results/branch-tree.tsv | cut -f1 | sort -u)
uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 256 \
  --iterations 1000000 --seconds 10 --repeat 5 \
  --names beasleyC3 leo1 n5-3 neos-3627168-kasai
```
