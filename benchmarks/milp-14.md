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
limit with matching bounds. Median time went from 67.55 to 67.47 ms.

Repairing the rounded LP solution found one new feasible point on
`neos-2657525-crna` in 4.38 ms. Its independently checked objective
was 19.2818674, far above the optimum of 1.810748. Neither build
found a point on the other 34 models within this limit.

## Repeated runs

[Five alternating trials](results/milp-14-repeat-m1-pro.tsv) at 250 ms
compare the pre-embedding `main` with the final solver. We selected
four wider gaps and two newly feasible cases from a preliminary run.
The retry in that run also applied to tiny models. After three tests
caught changed node-limit behavior, we restricted it to the original
sparse repair eligibility criteria.

* On `neos-2657525-crna`, the earlier build found no point in any
  trial. The new build reached 19.2818674 in all five.
* Both builds found a feasible point on `timtab1` in all five repeats.
  The median cost was 1,172,153 for both. The difference in point
  coverage on this model in the preliminary sweep did not repeat.
* Median costs and bounds matched on `binkar10_1`, `cost266-UUE`
  and `exp-1-500-5-5`.
* On `fiball` both costs were 266. The bound weakened in all five
  trials. The median fell from 111.55 to 90.07 as the median iteration
  count fell from 17,924 to 17,191.

## Reproduction

Use the [milestone 12 setup](milp-12.md#reproduction) on Apple M1 Pro
with one CPU thread and f64. Compare `761ee17` and `8d56957` for the
one-iteration test using the same 178 names and default root command.
Use `761ee17` and `ace3fbe` for the retry sample. For the five repeats
save `cd18588` as `.cache/main` and use `ace3fbe` as `.cache/after`.

```sh
awk -F '\t' '$5 == "jkopt" && $12 == "" && $15 > 1 {print $1}' \
  benchmarks/results/milp-12-paired-m1-pro.tsv > .cache/retry-names
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --iterations 1000000 --nodes 1 --seconds 0.5 --names $(cat .cache/retry-names)
uv run scripts/compare_miplib_root.py .cache/main .cache/after \
  --iterations 100000000 --nodes 1000000000 --seconds 0.25 --repeat 5 \
  --names binkar10_1 cost266-UUE exp-1-500-5-5 fiball timtab1 neos-2657525-crna
```
