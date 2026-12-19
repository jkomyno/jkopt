Archived from an untracked scratch note, `m89/notes` (2026-12-16).


## Retrying with short rows first

After an unsuccessful dive, `71a1ac7` starts again from the original
intervals. It sorts row indices by the number of entries, then by
the first and last column. This gives priority to rows with few
variables and groups similar column ranges. Both passes share the
column index and the same deadline. The first can spend four million
work units and the second two million. Dividing the original four
million equally lost one early point on each sample.

The [paired early comparison](../../../../benchmarks/results/order-early.tsv) against
`97f74f8` tests the retry alone. We also [repeated the permutations](../../../../benchmarks/results/order-permutations.tsv)
with both builds. Each count is out of 88 models.

| Row order | Single pass | With retry |
| --- | ---: | ---: |
| Original | 15 | 16 |
| Reverse | 9 | 13 |
| Shuffle 1 | 8 | 13 |
| Shuffle 2 | 7 | 12 |
| Shuffle 3 | 7 | 12 |
| Succeeded in all five orders | 7 | 12 |

The new
build found a point on every input where the single pass succeeded. Three of the five additional
models that succeeded in every order are related drayage problems.
The input permutations measure robustness within a model. They do
not increase the number of distinct models tested.

Median early time rose from 24.39 to 29.36 ms on the 88. On the
[transfer replay](../../../../benchmarks/results/order-transfer-early.tsv) coverage rose
from 17 to 18 and median time rose from 5.72 to 6.24 ms. To rerun
an order, add `--row-order reverse` or `--row-order 1` to the root
comparison command above. Exports are verified on the original MPS.

