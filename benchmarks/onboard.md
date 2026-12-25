# Onboard replanning on a host

Reproduce the two measurements with the [CPU harness](harnesses/onboard.rs).

```sh
mise exec -- cargo bench --locked --bench onboard > flight-onboard.tsv
mise exec -- cargo bench --locked --bench onboard -- --stack > flight-stack.tsv
```

These [timings](results/flight-onboard.tsv) use the release profile on
an Apple M5 Pro, one CPU thread, with the bounded SCP path added to
`2b879ac`. Each case starts cold five times, with the order reversed
on alternate trials. Each trial simulates 200 consecutive observations.
There is no sleep between observations. The model interval and the
per-call wall-clock allowance are both 20 ms at 50 Hz and 5 ms at 200 Hz.
Every twentieth tick, starting at index 9, simulates budget pressure
by giving the caller only its 0.5 ms reserve.

Agents start at speed 1.5 m/s, three metres apart in parallel lanes.
The minimum separation is 1 m and neighbouring agents have 3.5 m links.
The reference for lane $j$ at time $t$ in seconds is
$(1.6t,3j+0.2\sin(t+j),0.05t)$. The array reverses lane order so the
planner must assign roles. Drag is 0.06 and effort weight is 0.5.
There is one forecast. Its horizon $H$ counts future samples.

Each call includes validation, fallback preparation, assignment,
optimization and physical acceptance. Forecast generation, output and a
second independent call to `Controller::replay` are outside the timer.
Only applied commands advance the simulation. The harness asserts
that both replays give the same states, and that accepted updates never
exceed attempts or the cap of eight. Each trial uses single shooting,
a KKT tolerance of $10^{-6}$ and the standard 10,000-iteration cap on
each inner SCP QP.

## Observations

Each row aggregates 1,000 calls including injected pressure and failed
solves. Jitter is the nearest-rank 99th percentile minus the median of
the measured latencies. The range is over five trial medians. A miss
means the call returned after its allowance. A solver deadline means
planning stopped at its cooperative limit, leaving time to return the
already checked fallback.

| Hz | Agents | H | Median µs | Trial medians µs | p99 µs | Jitter µs | Max µs | Misses |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 2 | 4 | 162.2 | 159.7 to 164.7 | 3794.3 | 3632.1 | 7138.2 | 0 |
| 50 | 4 | 4 | 685.2 | 682.4 to 690.1 | 11185.2 | 10500.0 | 11251.7 | 0 |
| 200 | 2 | 4 | 2791.5 | 2770.6 to 2815.4 | 3095.2 | 303.7 | 3134.0 | 0 |
| 200 | 4 | 4 | 4592.5 | 4591.9 to 4593.3 | 4616.1 | 23.7 | 4620.9 | 0 |
| 200 | 4 | 2 | 3917.3 | 3903.1 to 3932.7 | 4079.8 | 162.5 | 4190.1 | 0 |

All 5,000 commands passed replay. Each case had 50 pressure ticks with
no solve and 950 ticks with one outer attempt. Across the four-step
trials at 200 Hz with four agents, only the first solve in each trial
converged. The next three ticks used previously checked inputs, then
the session coasted. Small jitter in this case reflects repeated
termination near the 4.5 ms planning cutoff.

| Hz | Agents | H | Fresh | Previous | Coast | Solver deadlines | RMS distance (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 2 | 4 | 950 | 50 | 0 | 0 | 0.658293 |
| 50 | 4 | 4 | 950 | 50 | 0 | 0 | 0.657182 |
| 200 | 2 | 4 | 950 | 50 | 0 | 0 | 0.179275 |
| 200 | 4 | 4 | 5 | 15 | 980 | 945 | 0.160821 |
| 200 | 4 | 2 | 950 | 50 | 0 | 0 | 0.160816 |

RMS distance uses the applied position relative to the reference in
the agent's starting lane, averaged in squared metres over all agents
and ticks before taking the square root. At 200 Hz, shortening the
forecast for four agents allowed all 950 attempted solves to finish.
The 50 pressure ticks used cached commands. This shorter horizon
halved lookahead and left a single spare command. The two runs had almost
the same tracking error over this one-second simulation. The 50 Hz trials
cover four seconds, so the two rates cover different physical durations.

## Worker stack

The [separate stack run](results/flight-stack.tsv) uses macOS
`vmmap -wide -pages` on the benchmark process itself. The main thread
reads the dirty pages of the worker stack containing a live local
variable. It samples before and after each 200-tick loop. The page size
from `sysctl -n hw.pagesize` was 16 KiB.

In all five cases, the worker stack went from one dirty page (16 KiB)
to two (32 KiB).

This is a page-level footprint including thread startup, forecast
generation, controller work and the second replay. It excludes the heap.
It cannot give an exact peak stack depth or a worst-case execution time.
The [microcontroller measurements and fixed-point or C comparison](../PROBLEMS.md#hardware-dependent-work)
remain open.
