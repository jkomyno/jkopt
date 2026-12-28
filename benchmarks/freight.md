# Fixed and variable charges on small networks

The [third replay](regressions.md#third-full-replay) lost 4.28 on the median bound for shuffled
`k16x240b`. The model ships goods between 16 sites. Each directed
arc charges once when used and again for every unit shipped.
The [network solver](../src/pdlp/milp/network.rs) already recognized
the incidence matrix and one switch per arc. Extending it to
nonnegative integer rates allows a [subset calculation](../src/pdlp/milp/network/forest.rs)
to price the entire network.

First drop capacities. A cycle in the undirected support can be
removed without increasing cost. Adjust flow around it in a direction
that does not raise the variable cost, until at least one arc becomes
unused. Removing an unused arc cannot raise the fixed cost. On a
directed cycle, simply reduce all flows by their minimum.

In the resulting forest, the net demand on one side of each edge
determines its direction and flow. For each subset of sites and a
parent outside it, compare splitting into two branches with attaching
the whole subset through one site. A balanced component may also stay
disconnected. At most 16 sites take part and the root is absent from
the subset table. Reconstruction recomputes only the winning decisions.
All arithmetic in the table is integral. A solution of this relaxation
is accepted only after it satisfies the original capacities, bounds
and balances. An interruption leaves the ordinary search available.

The table stores 32-bit unsigned costs for all possible parents together.
Single-arc prices use 64 bits before narrowing. Adding two branches
saturates at `u32::MAX`. Costs are nonnegative, so discarding values
at or above this sentinel preserves any smaller optimum. A saturated
root yields no answer. The method also declines when the number of
subsets times the number of arcs exceeds 2²⁴.

## A network with 16 sites

In the [final comparison](results/repair/freight-controls.tsv), `05dcd13`
proved a cost of 11,393 before branching in 75 of 75 calls with zero
measured constraint violations. The published value is 11,392.99999884458.
The preceding build, `be36917`, stopped at the node or time limit
in every call. Each row gives medians of five pairs in each of the
original, reversed and shuffled (741607) orders, pooled over 15 pairs.

| Limit | Earlier cost | Earlier bound | Earlier gap | Earlier time | New time |
| --- | ---: | ---: | ---: | ---: | ---: |
| One node | 15,874 | 3,321 | 79.08% | 0.54 ms | 23.59 ms |
| 50 ms | 13,248 | 6,605 | 49.52% | 50.04 ms | 23.56 ms |
| 80% of minimum nodes | 12,865 | 7,984 | 38.50% | 883.15 ms | 23.69 ms |
| Median nodes | 12,865 | 8,028 | 38.43% | 1,019.77 ms | 23.43 ms |
| One second | 12,805 | 7,922 | 38.13% | 1,000.10 ms | 23.45 ms |

The two historical caps use [previous visits](results/climb/orion-local.tsv)
for each order. At one node median peak memory rose from 5.28 to
6.14 MiB. At one second it fell from 18.72 to 6.16 MiB. A node limit
allows the entire presolve, so the first row includes its extra cost.

## Short deadlines

The saved calls include development builds with `trial-` labels.
The first 64-bit table took about 44 ms. It spent one quarter of
the 50 ms limit on an unfinished calculation, improving the incumbent
but weakening the bound and widening the gap for all 15 pairs. An
estimate of the remaining work avoided that attempt. It restored the
median cost and bound on each layout, with three individual costs
and two individual bounds still worse.

For each subset partition, comparing all possible parents together
lowered the median time from 44.78 to 34.94 ms. Narrowing the table
took the next pair from 35.14 to 24.75 ms. In nine further pairs per
layout, budgets of two thirds and three quarters of 50 ms each closed
26 of 27 calls. Both missed the first launch of the newly built CLI.
Using the solver deadline directly closed 27 of 27 in 22.66 to
41.16 ms, before the independent five-round comparison above.

The cost estimate allows four nanoseconds per unordered split of
two disjoint subsets and two per arc per subset. It only decides
whether to attempt the relaxation. Expiration and cancellation still
stop the computation. Other machines can differ in both runtime
and the value of this dispatch estimate.

## Independent checks on small networks

The [generator](../scripts/check_network_charges.py) builds three to
six sites with a path and additional arcs. It enumerates flows off the
path. The net imbalance of each prefix then fixes the crossing path
flow. For fixed switches the bounded network has an integral optimum,
so this checks the answer independently. The [paired rows](results/repair/priced-networks.tsv)
use suffix 0 for `be36917` and 1 for `05dcd13`.

| Limits on freight | Pairs per cap | Earlier proofs at one node | New proofs at one node | Earlier nodes at 500 | New nodes at 500 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full demand on each arc | 432 | 90 | 432 | 1,197 | 0 |
| Individual capacities | 432 | 114 | 393 | 1,092 | 120 |

Across 192 models and three orders, the first-node runs found 633
feasible points before and 849 after. Of those, 579 and 849 respectively
attained the enumerated cost. No comparable cost or bound worsened.
The solver still needed ordinary search on 42 calls with individual
capacities. Both builds proved all 864 results at 500 nodes. Median
paired time fell by 58.54% at one node and 74.23% at 500 nodes.

A separate Rust test enumerates every flow in 128 four-site networks
with seven arcs. Other tests cover disconnected shipments, parallel
arcs, table saturation, interruption and a relaxed optimum that exceeds
the original capacity. These checks cover numerical solver decisions.
They provide no Lean proof of the search.

## Repeating the checks

Set `before` and `after` to the release CLIs built with `direct,threads`
at `be36917` and `05dcd13`. Use one CPU thread. Repeat the public
comparison with `--order reverse` and `--order 741607`. For the other
historical cap add `--median`. For a single node use `--node-limit 1`
with `--seconds 1`. For the time limits use `--node-limit 1000000000`
with `--seconds 0.05` or `--seconds 1`.

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/orion-local.tsv \
  --panel orion --names k16x240b --seconds 3 --rounds 5

for suite in loose tight; do
  for sample in '116307 24 3 918152' '472902 72 1 751927'; do
    set -- $sample
    mise exec -- uv run --no-project scripts/check_network_charges.py \
      "$before" "$after" --suite "$suite" --seed "$1" --count "$2" \
      --rounds "$3" --orders original reverse "$4" --nodes 1 500
  done
done
```

## Sharing the partition loop

The single-source tree and the forest calculations now use one
[partition iterator](../src/pdlp/milp/network.rs). Pinning the highest
bit of the set on one side covers each unordered split exactly once.
In `5afd536` the left masks increase. The tree keeps the last equal-cost
split and the forest takes the first. This preserves the previous
choices when two routings have the same price but different arc loads.

The [public comparisons](results/repair/network-splits.tsv) use
`1356023` as the baseline. Both directions kept all 45 tree proofs
on `p200x1188c` (15,078) and all 27 forest proofs on `k16x240b`
(11,393). At one node, median paired time changed as follows.

| Order of left masks | Tree | Forest |
| --- | ---: | ---: |
| Descending trial | +0.51% | +0.43% |
| Ascending, `5afd536` | +0.63% | −1.42% |

On the 1,728 generated pairs, both versions matched the baseline
costs, bounds, statuses, node counts and residuals exactly. The
[generated table](results/repair/priced-networks.tsv) records those
common results under suffix 1. Its final four timing columns give
the additional pairs for the descending and ascending traversals.
Both use the same starting positions as the first comparison.
At 500 nodes median paired time fell by 2.71% and 5.60% respectively.

Repeat the generated commands and one-node public command with
`1356023` and `5afd536`. Use nine rounds for both public models.
For `p200x1188c` run the following command first in the original order
and then with `--row-order` set to `reverse`, `908724`, `421819` and
`677286`. This command changes only the rows.

```sh
mise exec -- uv run --no-project scripts/compare_miplib_root.py \
  "$before" "$after" --names p200x1188c --seconds 1 --repeat 9
```
