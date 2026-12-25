# Trajectory derivatives and controller budgets

The [harness](harnesses/trajectory.rs) uses a single CPU thread and the
release profile on an Apple M5 Pro. These results use the derivative
change on top of `8fad9fb`. Each controller starts cold. Each cell has
one unreported warmup per path and five measured trials. SQP has a
two-second cooperative limit, 100 updates and a tolerance of $10^{-6}$.
Acceptance requires convergence and physical replay. The tables use
medians in microseconds.

## Planar derivative comparison

```sh
mise exec -- cargo bench --locked --bench trajectory -- --scaling
```

All agents start at speed 0.5 in parallel lanes three metres apart.
A single forecast advances the references by 0.6 metres each second.
Drag is 0.05. Before implementing the new path, the
[profile of the forward sweeps](results/flight-forward.tsv) spent
70% of the accepted eight-agent, three-step solve on derivatives.
Across the longer eight- and sixteen-agent cases that share reached
81% to 89%. All four hit limits. The sixteen-agent, three-step case
spent over 99% of its time in QPs.

Run `mise exec -- cargo test --locked --features trajectory-check --test trajectory`
for both derivative paths on carts, coupled states and scenario losses.
The planar and spatial library tests apply the same check to flight.
They compare each gradient and Jacobian entry against the other path
and a central difference with an absolute threshold of $10^{-7}$.

The [paired runs](results/flight-scaling.tsv) alternate path order.
Read each pair as forward / structured. A single entry applies to
both. J covers the full derivative callbacks including Newton probes.
QP covers subproblem setup, solution and retries. The remaining wall
time includes assignment, value calls, sparse conversion, solver
bookkeeping and replay. The limiter is the largest of those three
parts. The J ratio compares median time per derivative call since
the number of evaluations can differ. The solve ratio compares only
pairs accepted on both paths. A ratio above one favours stage blocks.

| Agents | H | Accepted | Updates | J µs | QP µs | Wall µs | Limiter | J ratio | Solve ratio |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 1 | 3 | yes | 8 | 7 / 14 | 1 | 17 / 26 | other / J | 0.50× | 0.65× |
| 1 | 10 | yes | 18 | 132 / 111 | 650 / 646 | 831 / 821 | QP | 1.19× | 1.01× |
| 1 | 20 | yes | 22 | 539 / 340 | 6292 / 6319 | 7052 / 6867 | QP | 1.59× | 1.03× |
| 2 | 3 | yes | 9 | 38 | 4 | 66 | J | 1.00× | 1.00× |
| 2 | 10 | QP cap | 2 | 86 / 56 | 584081 / 583711 | 584237 / 583847 | QP | 1.54× | n/a |
| 2 | 20 | yes | 32 | 3083 / 1170 | 57578 / 57558 | 62444 / 60465 | QP | 2.64× | 1.03× |
| 4 | 3 | yes | 10 | 166 / 127 | 15 | 252 / 211 | J | 1.31× | 1.19× |
| 4 | 10 | time | 2 | 393 / 169 | 2001580 / 2002004 | 2002240 / 2002408 | QP | 2.33× | n/a |
| 4 | 20 | steps | 100 | 48433 / 10741 | 8625 / 8572 | 65662 / 27901 | J | 4.51× | n/a |
| 8 | 3 | yes | 9 | 807 / 575 | 76 / 75 | 1174 / 914 | J | 1.40× | 1.28× |
| 8 | 10 | steps | 100 | 79025 / 22851 | 5765 / 5754 | 95242 / 38960 | J | 3.46× | n/a |
| 8 | 20 | steps | 100 | 302448 / 51833 | 32518 / 32529 | 373161 / 122663 | J | 5.84× | n/a |
| 16 | 3 | time | 2 | 1559 / 1059 | 2003508 / 2004286 | 2005530 / 2005757 | QP | 1.47× | n/a |
| 16 | 10 | steps | 100 | 583273 / 141461 | 24013 / 23928 | 652894 / 209635 | J | 4.12× | n/a |
| 16 | 20 | time / steps | 77 / 100 | 1759216 / 312140 | 113445 / 117438 | 2019197 / 599506 | J | 7.18× | n/a |

Both paths accepted the same 35 of 75 calls. The largest paired
objective difference was below $7.13\times10^{-14}$. At three steps,
the two paths tied at two agents. The first clear reduction in both
derivative and solve times came at four agents. The eight-agent calls
took 1,146 to 1,243 µs with forward sweeps and 905 to 933 µs with blocks.
For one agent, the ten-step wall times overlap. At twenty steps the
ranges were 6,934 to 7,137 µs and 6,716 to 6,908 µs. Most of that time
went to the QP.

The [default](../docs/trajectory.md#differentiation) uses a conservative
crossover at 24 variables and requires at least as many variables as
local directions.

“QP cap” means the QP hit its inner iteration limit, “steps” the outer
update cap and “time” the cooperative deadline. On failed calls the two
paths can produce different last iterates. For instance, at four agents
and twenty steps the final KKT residual rose from 0.100 to 0.118. Neither
iterate passed. The sixteen-agent, twenty-step case reached 100 updates
with stage blocks, still short of convergence. See the raw rows for
residuals, violations and callback counts.

## Spatial formation

```sh
mise exec -- cargo bench --locked --bench trajectory -- --formation
```

This second workload measures accepted controller calls with the default
derivative selection. Agents start 2.5 metres apart at 0.8 m/s with
adjacent links limited to 3.2 metres. References climb and turn in
alternating lateral directions over 0.2-second intervals. Drag is 0.03
and the effort weight is 0.5. The 5 ms and 20 ms budgets below concern
the time available to compute an update, independent of the model step.

[Five trials per size](results/flight-formation.tsv) give these wall times.
The two rightmost columns count calls above each budget.

| Agents | H | Accepted | Updates | Cost | Median µs | Range µs | > 5 ms | > 20 ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 5 | 5/5 | 4 | 0.093559657 | 502 | 481 to 543 | 0 | 0 |
| 4 | 10 | 5/5 | 8 | 0.304075802 | 2614 | 2498 to 2654 | 0 | 0 |
| 8 | 5 | 0/5 | 1 | timeout | 2014028 | 2013843 to 2014261 | 5 | 5 |
| 8 | 10 | 5/5 | 11 | 0.608151604 | 11897 | 11819 to 12162 | 5 | 0 |
| 16 | 5 | 5/5 | 4 | 0.374238628 | 9701 | 9571 to 9795 | 5 | 0 |
| 16 | 10 | 5/5 | 11 | 1.216303208 | 60510 | 60315 to 60850 | 5 | 5 |

At ten steps the controller accepted every call. All eight-agent
trials exceeded 5 ms, and all sixteen-agent trials exceeded 20 ms.
The shorter eight-agent problem timed out on every trial. A shorter
horizon alone therefore does not guarantee a usable answer in budget.
These measurements give a centralized reference for comparing
distributed replanning on the same ten-step workload.
