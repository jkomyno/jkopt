# Milestone 13. Pricing overlapping constraints

## One simplex iteration

On [178 MIPLIB models](results/milp-13-root-m1-pro.tsv), combining
row prices improved ten lower bounds and weakened none at a relative
or absolute tolerance of 1e-8. Both builds returned 171 finite bounds,
73 feasible points with matching costs and ten optimal solutions.
Median solve time rose from 6.74 to 6.84 ms. On `nw04` the extra
work took 5.76 ms, with the bound rising from 1,180 to 1,862.

| Model | Previous bound | New bound | Feasible cost |
| --- | ---: | ---: | ---: |
| cod105 | −171 | −18 | −12 |
| n3div36 | 55,800 | 62,800 | 187,000 |
| neos-662469 | −32,963 | −9,441.69 | — |
| rocII-5-11 | −286.95 | −170.52 | — |

For example, each of the 1,024 constraints in `cod105` limits a sum of
56 binary variables to one. Each variable occurs 56 times. Summing
gives an upper bound of 1,024 / 56 on the count. Integer rounding
limits it to 18. The [pricing algorithm](../docs/architecture.md#early-row-prices)
finds this bound without recognizing the particular matrix.

## Fixed simplex work

[Five alternating trials](results/milp-13-relax-m1-pro.tsv) per LP
matched status, iteration count, printed objective and printed dual
in all runs. Medians below are solve times in milliseconds.

| Relaxation | Previous | New |
| --- | ---: | ---: |
| 30n20b8 | 24.75 | 22.03 |
| air05 | 73.60 | 72.50 |
| binkar10_1 | 21.74 | 21.85 |
| cod105 | 857.93 | 865.72 |
| decomp2 | 181.72 | 184.08 |
| fast0507 | 144.84 | 142.22 |
| glass-sc | 195.97 | 197.98 |
| mas74 | 0.276 | 0.278 |
| neos-1122047 | 164.81 | 164.21 |
| rail507 | 143.60 | 143.72 |

The largest change was an 11% reduction on `30n20b8`. All other
changes were within 2%. This experiment measures cost per fixed
amount of work. Eight relaxations hit the 2,048 iteration cap.
It does not establish a general reduction in time to optimality.

## Reproduction

Follow [the milestone 12 instructions](milp-12.md#reproduction) on
Apple M1 Pro with one thread and f64. Use `4694fdb` as the earlier
build (`feat` in the LP file), `a6b57b7` for the one-iteration
comparison and `761ee17` for the LP measurements (`m13`).
The [embedding comparison](embedding.md) isolates the API changes.
Use the root command with its default one-node and one-iteration limits
and the simplex command on the ten inputs above.
