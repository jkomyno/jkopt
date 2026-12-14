# Milestone 14. Better integer solutions at the root

## Before the LP finishes

[Two builds on 178 MIPLIB inputs](results/milp-14-root-m1-pro.tsv)
each had one node, one iteration and 250 ms. Both found 73 feasible
points, returned 171 finite bounds and proved ten optima. Of the 73
points, 14 costs improved and 59 matched within 1e-8 relative or
absolute tolerance. Every bound matched. Median solver time rose
from 7.04 to 8.26 ms.

The new [repair pass](../docs/architecture.md#sparse-repair) can pay
a shared cost by changing two integer variables at once. Examples
of the measured changes follow. Smaller costs are better on all
these inputs.

| Model | Milestone 13 | Milestone 14 |
| --- | ---: | ---: |
| n3div36 | 187,000 | 170,600 |
| mik-250-20-75-4 | −39,946 | −40,087 |
| mzzv11 | −5,568 | −5,598 |
| sp98ar | 764,653,404 | 736,037,052.96 |

Presolve and heuristics run before the iteration counter advances.
Their time limits can change how much work is done, even with one
iteration. For example, the earlier build found a cost of 370 on
`comp07-2idx` here and 326 in the [previous run](milp-13.md). The
new build found 313. The 14 changes include that comparison.

## After solving the first LP

A [separate comparison](results/milp-14-retry-m1-pro.tsv) selected
the 35 inputs where the [milestone 12 run](milp-12.md) visited
multiple nodes without finding an integer point. Each build had one
node, one million iterations and 500 ms. All runs stopped at the node
limit with matching bounds. Median time went from 71.30 to 74.74 ms.

Repairing the rounded LP solution found one new feasible point on
`neos-2657525-crna` in 4.65 ms. Its independently checked objective
was 19.2818674, far above the optimum of 1.810748. Neither build
found a point on the other 34 models within this limit.

## Reproduction

Use the [milestone 12 setup](milp-12.md#reproduction) with commits
`761ee17` and `8d56957` on Apple M1 Pro with one CPU thread and f64.
Use the same 178 names and default root command. For the retry sample
select the rows as follows.

```sh
awk -F '\t' '$5 == "jkopt" && $12 == "" && $15 > 1 {print $1}' \
  benchmarks/results/milp-12-paired-m1-pro.tsv > .cache/retry-names
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --iterations 1000000 --nodes 1 --seconds 0.5 --names $(cat .cache/retry-names)
```
