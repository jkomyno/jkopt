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

## Per-agent replanning

```sh
mise exec -- cargo bench --locked --bench trajectory -- --distributed
mise exec -- cargo bench --locked --bench trajectory -- --binding
```

With the [per-agent planner](../jkopt-flight/distributed.md) added to
`603df4b`, the harness repeats the ten-step spatial formation above.
The earlier 11,897 and 60,510 µs medians at eight and sixteen agents
exceeded the 5 ms budget. Both planners run cold on a single CPU thread
in alternating order, with the same two-second deadline and 1e-6
tolerance. Setup of the controller object precedes timing. The timed
call includes assignment, all subproblem setup, solution and replay.
Each solver gets one warmup, then five trials for each cell.
A second untimed replay checks roles, costs and the three Bernstein
coefficients of every pair on every interval.

### Ten-step formation

The [30 calls](results/flight-distributed.tsv) all passed. There were
no solver timeouts or rejections. Times are medians with ranges in µs.
Each per-agent run took five outer updates and 86 consensus rounds.
The last column counts local solver sessions and calls to those sessions.

| Agents | Joint SQP µs | Joint updates | Per-agent µs | Largest cost gap | Sessions / calls |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4293 (3782 to 5520) | 8 | 1027 (842 to 1251) | 7.66e-15 | 20 / 344 |
| 8 | 12048 (11885 to 13265) | 11 | 1355 (1341 to 1361) | 1.11e-13 | 40 / 688 |
| 16 | 60273 (59939 to 60602) | 11 | 3386 (3303 to 3471) | 2.31e-13 | 80 / 1376 |

The final disagreement was zero. The dual residual was at most 1.95e-8
and the largest proposed command change was 3.76e-7 or less. All
per-agent calls finished within 5 ms here. Pairwise separation had at
least 4.23 square metres of slack. These timings concern this workload
on one host. The next comparison exercises active bounds.

### One-step binding limits

Each pair starts at rest two metres apart. The parallel lanes are five
metres apart. Each reference asks for 0.9 m of travel along a fixed
heading. Inward motion has a one-metre separation limit. Outward motion
has a three-metre link limit. The mixed case alternates these directions
by lane. In either direction the total travel of a pair is at most
one metre. Symmetry and strict convexity give 0.5 m per agent at the
optimum, with cost $0.4^2 + 0.1(0.5)^2 = 0.185$ per agent.

The [90 calls](results/flight-binding.tsv) include all rejected answers.
Each entry shows the result of all five trials, with median µs including
time to rejection. The last column counts consensus rounds across all
outer updates in a single call.

| Limit | Agents | Joint SQP result | Joint µs | Per-agent result | Per-agent µs | Rounds |
| --- | ---: | --- | ---: | --- | ---: | ---: |
| Separation | 4 | accepted | 66 | accepted | 199 | 132 |
| Separation | 8 | accepted | 339 | accepted | 368 | 140 |
| Separation | 16 | QP cap | 1000650 | accepted | 825 | 148 |
| Mixed | 4 | replay rejected | 69 | accepted | 179 | 132 |
| Mixed | 8 | replay rejected | 370 | accepted | 355 | 140 |
| Mixed | 16 | QP cap | 1011704 | accepted | 824 | 148 |
| Links | 4 | replay rejected | 64 | accepted | 18 | 5 |
| Links | 8 | replay rejected | 334 | accepted | 40 | 5 |
| Links | 16 | QP cap | 1027052 | accepted | 126 | 5 |

Joint SQP was faster for both sizes where both planners passed.
It accepted 10 of 45 calls. Physical replay rejected 20 and the
QP hit an iteration limit on 15. Neither planner timed out.
The per-agent planner accepted all 45 and the largest absolute error
against the analytic cost was 1.84e-7. The ten paired successes
agreed within 1.19e-7. The two solvers use different stopping tests.
The raw files report KKT and violation for joint SQP, and agreement,
dual residual and step size for consensus.
