# Does a feasibility funnel help SQP?

The [funnel](nlp.md#funnel-acceptance) recovered the curved clearance
problem where the merit search stopped. Keep **merit as the default**.
Both methods accepted every feasible flight case. The funnel needed more
QP calls on the tight cases and returned a higher cost on one of them.

## Nonlinear problems

Each cell gives **merit / funnel**. Counts are per trial and were identical
across ten trials. Times are medians of the sum of all call times in each
trial, including failures. Steps count accepted outer updates. QP calls
include attempts through the active, sparse and general QP routines,
including corrections and retries. The last column before time counts
accepted feasibility restoration steps. Only the funnel has this phase.

| Problem | Accepted | Rejected | Timeouts | Steps | QP calls | Restorations | Time (µs) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Five controls without rows | 5 / 5 | 0 / 0 | 0 / 0 | 164 / 164 | 28 / 28 | 0 / 0 | 305.1 / 305.0 |
| Seven original constrained problems | 7 / 7 | 0 / 0 | 0 / 0 | 53 / 50 | 65 / 93 | 0 / 0 | 993.2 / 1009.0 |
| Inconsistent first linearization | 1 / 1 | 0 / 0 | 0 / 0 | 4 / 6 | 7 / 10 | 0 / 1 | 8.5 / 10.5 |
| Curved clearance | 0 / 1 | 1 / 0 | 0 / 0 | 1 / 5 | 6 / 8 | 0 / 1 | 9.2 / 9.1 |
| Six-stage pendulum | 1 / 1 | 0 / 0 | 0 / 0 | 22 / 22 | 22 / 27 | 0 / 0 | 74.6 / 88.7 |
| All 15 | 14 / 15 | 1 / 0 | 0 / 0 | 244 / 247 | 128 / 166 | 0 / 2 | 1392.5 / 1423.7 |

For clearance, minimize $100x$ on $[0,2]$ subject to $x^2\ge1$.
At $x=0.25$ the linearization requires $x\ge2.125$. The penalized
step reached zero and the merit search stopped with `StepTooSmall`,
violation 1 and KKT residual 17.59375. A restoration step let the
funnel reach the feasible branch and finish at $x=1$ to within
$10^{-12}$. Both methods use the same search on problems without rows.

The [NLP rows](results/nlp-funnel.tsv) use a 2 s limit and $10^{-8}$
tolerance. Acceptance requires convergence and an independent check of
bounds, objective and distance to the known solution. For the pendulum
the [harness](harnesses/nlp/funnel.rs) replays each torque, allows
less than $10^{-5}$ angle error and requires an objective below 90%
of the cost with zero torque.

## Flight controller

Each trial uses the same three-step horizons, six observations per series
and two cache policies. The 108 original calls cross one, two and four
agents with one, two and four forecasts. Tight cases add two agents
tracking inward across a one-metre separation limit, a nearby disc, and
a moving disc that grows each interval. Each method owns its own cache.
`start` is the policy and `source` records the seed actually used.
The first tick and calls after rejection are cold.

| Case | Accepted | Rejected | Timeouts | Steps | QP calls | Restorations | Time (µs) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 108 / 108 | 0 / 0 | 0 / 0 | 953 / 1046 | 1376 / 1230 | 0 / 0 | 12874.5 / 13542.5 |
| Tight separation | 12 / 12 | 0 / 0 | 0 / 0 | 117 / 116 | 176 / 182 | 0 / 0 | 1038.5 / 1061.0 |
| Static disc | 12 / 12 | 0 / 0 | 0 / 0 | 139 / 138 | 209 / 225 | 0 / 2 | 988.0 / 974.5 |
| Moving zone | 12 / 12 | 0 / 0 | 0 / 0 | 159 / 164 | 163 / 173 | 0 / 0 | 639.5 / 677.0 |
| All tight | 36 / 36 | 0 / 0 | 0 / 0 | 415 / 418 | 548 / 580 | 0 / 2 | 2659.0 / 2715.5 |
| All feasible | 144 / 144 | 0 / 0 | 0 / 0 | 1368 / 1464 | 1924 / 1810 | 0 / 2 | 15539.0 / 16242.0 |
| Blocked control | 0 / 0 | 12 / 12 | 0 / 0 | 168 / 88 | 576 / 288 | 0 / 88 | 39167.0 / 5196.5 |

The [flight rows](results/trajectory-funnel.tsv) cover assignment,
optimization and physical replay inside 250 ms with a $10^{-6}$ tolerance.
The [harness](harnesses/trajectory/funnel.rs) then checks the states,
intervals, effort, scenario costs, KKT residual and violation. On shifted
tick 3 of the static disc case, merit turned right and cost 0.05020.
Funnel turned left and cost 0.45498. Both paths cleared the disc. The
absolute objective difference on every other feasible pair was below
$3.63\times10^{-8}$. A KKT check only establishes first-order stationarity.

The blocked case has an obstacle 0.42 m ahead with radius 0.38 m. Even at
the turn limit, the first chord passes within $0.42\sin(1)<0.38$ m
and extends past the closest point. Every merit solve stopped with
`LineSearchFailed`. Per trial the funnel recorded eight
`LineSearchFailed` and four `StepTooSmall` stops. Including these
controls would make the funnel look much faster. Their rejection time
does not measure the cost of obtaining a usable plan.

## Reproduce

Apple M5 Pro, Rust 1.100.0, single CPU thread, release benchmark profile.
Both panels alternate which method goes first. Each solve has a limit
of 100 accepted steps. Timing excludes model setup and post-solve checks.
The counters are per thread and leave derivative selection automatic.

```sh
export JKOPT_FUNNEL_TRIALS=10
mise exec -- cargo bench --locked -p jkopt --features trajectory-check --bench nlp -- --funnel
mise exec -- cargo bench --locked -p jkopt-flight --bench trajectory -- --funnel
```
