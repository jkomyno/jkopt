# When to reuse a plan

On the [six-tick controller panel](results/trajectory-seeds.tsv), the
lowest-cost safe seed often came from keeping the previous plan at frame
zero. Translating every position by the same amount leaves the tracking
problem unchanged. Dropping the first command in that case can move the
controller away from a solution. When the forecast speed changed, the
[gate](../docs/flight.md#feedback-and-failure) chose a cold start on 64
of 68 changes and shifted on the other four. These observations are
scripted. They do not measure performance in closed-loop flight.

## Matched calls

The [harness](harnesses/trajectory/seeds.rs) ran on one CPU thread on
an Apple M5 Pro with Rust 1.100.0, using the release benchmark profile.
Each method, case, tick and trial has three calls in rotating order.
Cold clears the cache. Shifted always drops the first frame and repeats
the last. Gated checks the three candidate sequences on the new
observation. Warm candidates must pass physical replay. The maximum row
violation must be within one solver tolerance of the best safe candidate.
The tie breaker minimizes the objective plus the sum of absolute
violations. This keeps small improvements in cost from compensating for
a materially worse violation.

All **3,672 calls** passed with a 250 ms budget, 100 accepted updates
and a tolerance of $10^{-6}$. The controller clock includes assignment,
seed selection, optimization and physical replay. The harness independently
advances the accepted controls and checks the states, scenario totals,
effort and objective after timing. The largest measured controller call
took 119.152 ms. Maximum reported violation was below $3.35\times10^{-7}$
and the largest difference in cost within a triple was below
$1.51\times10^{-8}$.

The three-step panel uses one, two and four agents crossed with one, two
and four forecasts. The ten- and twenty-step panels cross one and two of
each. In the translated panel both observations and forecasts advance
0.5 m per tick. The reference speed stays 0.6 m/s. In the changing panel
it drops to 0.4 at tick 2 and rises to 0.7 at tick 4.

Each table entry lists **cold / shifted / gated**. Steps sum the five
calls after the common first tick across all shapes in one trial. The
three trials agreed on these counts. Time is the median across those
calls in all trials, in microseconds.

| Steps ahead | Forecast | Method | Accepted updates | Time (µs) |
| ---: | --- | --- | ---: | ---: |
| 3 | Translated | SQP | 374 / 423 / 0 | 65 / 83 / 10 |
| 3 | Translated | SCP | 336 / 572 / 0 | 61 / 131 / 11 |
| 3 | Changing | SQP | 248 / 266 / 84 | 35 / 40 / 16 |
| 3 | Changing | SCP | 237 / 332 / 90 | 37 / 38 / 16 |
| 10 | Translated | SQP | 443 / 421 / 0 | 612.5 / 642.5 / 22 |
| 10 | Translated | SCP | 502 / 518 / 0 | 1416 / 1452 / 21.5 |
| 10 | Changing | SQP | 272 / 275 / 92 | 240 / 270 / 27.5 |
| 10 | Changing | SCP | 310 / 323 / 105 | 365 / 378 / 28 |
| 20 | Translated | SQP | 679 / 594 / 0 | 4217.5 / 3594 / 53 |
| 20 | Translated | SCP | 793 / 852 / 0 | 21252.5 / 19339 / 62 |
| 20 | Changing | SQP | 436 / 443 / 147 | 1885 / 2019.5 / 94 |
| 20 | Changing | SCP | 511 / 524 / 175 | 3329 / 3434.5 / 98 |

The first tick adds 78, 91 and 137 SQP updates per policy at horizons
3, 10 and 20, respectively. For SCP it adds 68, 98 and 155. A zero in
the table means the returned seed satisfied the solver checks without
another accepted update. Checking the seed still takes time.

On the two change ticks alone, the gate tied cold at horizons 3 and 10.
At 20 it used 147 versus 151 SQP updates and 175 versus 176 SCP updates.
Most of the aggregate improvement came from repeated relative forecasts.

The [archived 216 calls](results/problems/trajectory.tsv) took 398 / 410
SQP updates and 388 / 550 SCP updates after tick zero. Repeating the
experiment on `ff0f31b` gave 393 / 411 and 388 / 551. This revision
also changes the QP active-set solver, epigraph handling and dense
curvature repair. Its no-flag 216 calls agreed with the two corresponding
policies above on status, steps, residuals and cost. Use the same-revision
rows to assess the gate.

## Adaptive shooting

The [second panel](results/trajectory-adaptive.tsv) pairs fixed and
[adaptive multiple shooting](../docs/trajectory.md#adaptive-multiple-shooting)
on one- and two-agent flight and two nonlinear pendulum starts. Each
case uses horizons 3, 5 and 10 with shooting spans 1 and 2. The benchmark
checks pendulum derivatives and replays both plants. Cases alternate
which policy runs first. All 288 solves passed. The largest paired
objective difference was below $1.24\times10^{-11}$.

| Method | Fixed / adaptive updates per trial | Fewer / tied / more steps | Median call (µs) | Total for three trials (ms) |
| --- | ---: | ---: | ---: | ---: |
| SQP | 334 / 257 | 20 / 2 / 2 | 166.5 / 190 | 70.382 / 54.502 |
| SCP | 328 / 257 | 18 / 0 / 6 | 164.5 / 195.5 | 58.487 / 50.401 |

The extra rollout and derivative work raised the median time per call.
The longer cases brought the total time down. Per trial SQP accepted
86 forward resets and switched to single shooting once. SCP accepted
80 resets and kept all layouts. The comparison measures segment BFGS,
forward resets and the switch together. The integration tests exercise
the switch for both methods on an analytic quadratic.

## Reproduce

```sh
mise exec -- cargo bench --locked --bench trajectory
JKOPT_TRAJECTORY_TRIALS=3 mise exec -- cargo bench --locked --bench trajectory -- --seeds
JKOPT_TRAJECTORY_TRIALS=3 mise exec -- cargo bench --locked --bench trajectory -- --adaptive
```

The last two commands print TSV to standard output. Append `--quick`
for a pilot. Keep failures in the output when comparing runs.
