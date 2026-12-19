Archived from an untracked scratch note, `tri/lp.md` (2026-12-18).

### Netlib trials

In `c737068`, selected wide LPs get a larger fraction of the existing
deadline for Newton steps. More sparse mixed LPs can eliminate variables
while preserving bounds as rows. Some large bases with free columns
also reuse simplex pricing weights during the auxiliary solve.

The [91-model sweep](../../../../benchmarks/results/pareto/netlib-trials.tsv) used one second,
`1e-8` residual and relative objective error checks and three rounds.
jkopt times solver construction and solve. HiGHS times `run` and
Gurobi times `optimize` after model construction. Gurobi excluded 27
cases under its license. Joint comparisons include time and all three
residuals. The objective error is a condition for inclusion.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 90 / 89 | 89 | 39 / 50 | 7 / 3 | 35 / 50 |
| HiGHS 1.16.1 | 90 / 86 | 86 | 82 / 4 | 80 / 3 | 13 / 1 |
| HiGHS IPM 1.16.1 | 90 / 88 | 88 | 86 / 2 | 86 / 2 | 15 / 0 |
| Gurobi 14 | 90 / 62 | 62 | 62 / 0 | 58 / 0 | 7 / 0 |

Only `dfl001` still timed out for jkopt. The new build also beat
HiGHS IPM on `nesm` and `stocfor2`, which the previous build lost.
The three disjoint regressions against the previous build were
`sc205`, `scorpion` and `ship04l`. Median increases were 15, 16 and
36 microseconds respectively. The table shows medians and ranges in
milliseconds. A timeout means at least one trial missed the limit.

| Model | Previous | jkopt | HiGHS | HiGHS IPM |
| --- | ---: | ---: | ---: | ---: |
| pilot | 382.997 (380.492–400.745) | 361.383 (343.824–371.475) | 684.648 (683.771–687.172) | 428.953 (426.824–439.028) |
| pilot87 | Timeout | 737.885 (710.773–748.063) | Timeout | 975.222 (966.244–998.872) |
| greenbeb | 649.114 (643.223–669.508) | 615.598 (597.212–818.765) | 370.063 (366.938–380.606) | 176.616 (173.803–187.009) |
| stocfor2 | 44.948 (44.239–45.343) | 19.090 (19.003–19.248) | 17.202 (16.966–34.214) | 34.003 (33.705–44.257) |
| nesm | 74.990 (74.400–75.077) | 43.395 (41.968–44.383) | 107.905 (105.880–116.342) | 66.969 (66.857–69.334) |
| dfl001 | Timeout | Timeout | Timeout | Timeout |
| maros-r7 | 416.753 (389.561–512.378) | 397.323 (395.030–401.099) | 513.387 (510.694–515.756) | 346.150 (344.776–358.374) |

In a [seven-round follow-up](../../../../benchmarks/results/pareto/netlib-green.tsv) on
`greenbeb`, median time fell from 648.583 ms (634.409–762.312) to
606.245 ms (600.446–634.824). The ranges overlap. The exploratory run
took 6,770 pivots with sparse auxiliary pricing and 7,672 with exact
pricing. HiGHS still had a substantial lead in the full sweep.

