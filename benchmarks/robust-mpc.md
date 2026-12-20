# Robust MPC under gusts, sensor error and actuator delay

The revised robust controller uses 100 ms of known route preview,
estimates velocity from consecutive positions and reserves an extra
0.08 m/s of speed margin. It assumes noise-free positions. This explains
its immunity to injected velocity bias. It cannot be extrapolated to
noisy sensors. Tracking uses the original target change times.

Both arms now use primal and dual steps 0.24 and 10, the same 256-step
cap and 5 ms deadline. Nominal remains the default. Over [five timed
repetitions](results/mpc-stress.jsonl) each arm saw 200 forced deadlines
and zero extra misses. Robust had zero capped frames on all three traces.
The original robust controller had 22 per clean flight.

| Trace | RMS m, nominal / robust | Recovery ms, nominal / robust | Median µs, nominal / robust |
| --- | ---: | ---: | ---: |
| Clean | 0.697 / 0.669 | 2495 / 2395 | 18.79 / 18.88 |
| Outage | 0.699 / 0.672 | 2475 / 1800 | 18.46 / 18.17 |
| Mixed | 0.708 / 0.680 | 2495 / 2425 | 18.83 / 18.54 |

The [grid](results/mpc-grid.jsonl) first exceeded the speed limit at
2.25 m/s² gust or 275 ms delay for robust. No tested velocity bias caused
a violation. The new reserve is 0.28 + 0.35t in speed and
0.05 + 0.28t + 0.175t² in position. Extreme disturbances still produced
34 traces with speed violations and 3,629 capped frames across the grid.
The worst gust excess rose from 0.692 to 0.751 m/s.

An [ablation](results/mpc-ablation.jsonl) gave both controllers the same
preview and velocity estimator. Removing margins reduced mixed RMS to
0.664 m but exceeded speed by 0.0114 m/s and violated speed on 81 traces.
Preview accounts for much of the tracking gain. In the [updated QP
replay](results/mpc-solvers.jsonl), jkopt and OSQP each passed 4,759 of
4,760 attempts. Clarabel passed all. All three passed every robust QP.
The host ran more iterations per flight with the new steps. No embedded
hardware was measured.

## Original controller

The [static controller](../embedded/examples/mpc/main.rs) can trade
tracking accuracy for speed margin. On a combined disturbance, the nominal
controller exceeded the 1.5 m/s axis limit by 0.0455 m/s. Tightening the
QP bounds removed the violation, increased position RMS by 0.012 m and
delayed recovery by 50 ms. The nominal controller remains the default.

## Reproduce the revised runs

From the repository root on a CPU, run

```sh
mise exec -- cargo build --locked --release -p jkopt-embedded --example mpc
target/release/examples/mpc --ablation > /tmp/mpc-ablation.jsonl
target/release/examples/mpc --grid > /tmp/robust-grid.jsonl
target/release/examples/mpc --stress > /tmp/robust-timed.jsonl
target/release/examples/mpc --export | mise exec -- uv run scripts/compare_robust_mpc.py > /tmp/robust-solvers.jsonl
mise exec -- cargo test --locked -p jkopt-embedded --example mpc
```

## Original controller and test conditions

Both controllers use the [same plant, targets and static f32 matrices](../embedded/README.md#model-and-measurement).
The [robust variant](../embedded/examples/mpc/stress.rs) tightens both
ends of every predicted state interval. At horizon time t in seconds it
reserves 0.2 + 0.35t m/s of speed and 0.05 + 0.2t + 0.175t² m of position.
These margins integrate a 0.35 m/s² acceleration disturbance, 0.05 m
initial position error and 0.1 m/s velocity error. The extra 0.1 m/s
allows for a 25 ms lag between acceleration commands up to 4 m/s² apart.
The fixed lag shifts the command sequence, so the difference of integrated
commands is bounded by the difference between its two end intervals.
These are prediction margins. They do not prove recursive feasibility or
protect against arbitrary disturbances during braking.

Each flight starts from rest and runs 2,400 simulated frames at 200 Hz.
Frame numbers start at zero. From frame 930 through 1029 the gust pushes
toward negative x and the measured x velocity has a positive bias. This
understates speed while moving left. A FIFO delays all commands, including
braking, throughout the flight. Its initial contents command hover.
Frames 970 through 989 force a solver deadline before the first iteration.
The fallback and stopping check use the measured state. The independent
plant measurements use true position and speed and the applied thrust and
tilt, excluding wind from actuator effort.

## First observed failures

The [deterministic grid](results/robust-grid.jsonl) runs both arms on
129 traces. Only injected misses advance the solver clock. Each sweep
changes one parameter with the same 20-frame outage. A failure is any
positive excess over a physical limit at a sampled frame. The first
failure is the smallest tested magnitude for this direction and timing.
The sweep makes no monotonicity assumption.

| Disturbance | Grid | First nominal failure | First robust failure | Worst speed excess, nominal / robust |
| --- | --- | ---: | ---: | ---: |
| Gust | 0 to 4 m/s² by 0.25 | 0.75 m/s² | 2 m/s² | 0.905 / 0.692 m/s |
| Velocity bias | 0 to 1.5 m/s by 0.05 | 0.15 m/s | 1.15 m/s | 0.364 / 0.362 m/s |
| Actuator delay | 0 to 400 ms by 5 | 95 ms | 250 ms | 0.583 / 0.298 m/s |

No trace exceeded position, thrust or tilt limits. Recovery requires 40
consecutive frames within 0.1 m and 0.1 m/s on each axis. We count time
from the end of frame 1029 through the last qualifying frame. The next
target arrives at frame 1600. A null result means recovery was not
observed by then. This happened on 32 nominal and 29 robust traces.

## Shared 5 ms deadline

[Five repetitions](results/robust-timed.jsonl) alternate arm order on
each case. Clean flights have no disturbance or outage. Outage flights
inject just the 20 misses. Mixed flights add a 0.35 m/s² gust, 0.1 m/s
bias and five frames of delay. Each axis uses at most 256 iterations at
tolerance 1e-4. The controllers brake on any failed axis. All trials of
each pair reproduced the same tracking, recovery and cap counts.

| Trace | Controller | RMS (m) | Recovery (ms) | Capped frames | Median of medians (µs), range | Max (µs) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Clean | Nominal | 0.697 | 2495 | 0 | 10.875 (10.750 to 11.333) | 1184.416 |
| Clean | Robust | 0.720 | 2585 | 22 | 10.791 (10.709 to 11.042) | 243.750 |
| Outage | Nominal | 0.699 | 2475 | 0 | 10.625 (10.416 to 10.792) | 1220.583 |
| Outage | Robust | 0.726 | 2595 | 22 | 10.708 (10.666 to 10.792) | 424.833 |
| Mixed | Nominal | 0.708 | 2495 | 1 | 10.791 (10.708 to 11.000) | 193.084 |
| Mixed | Robust | 0.720 | 2545 | 3 | 10.833 (10.541 to 10.875) | 1450.167 |

There were 400 forced misses across 72,000 frames and zero additional
misses. Timings exclude forced misses. The timer includes measurement,
QP updates, all attempted axes and the stopping check. It excludes plant
integration, command queuing, fallback calculation, logging and sorting.
Clocks were unpinned on a shared Apple M1 Pro. The timing ranges overlap.
The comparison supports no claim of speedup or worst-case hardware latency.

## Independent QP replay

The [replay script](../scripts/compare_robust_mpc.py) takes the first
axis of each non-injected frame in the deterministic mixed flight. It
derives the matrices from the double integrator and rounds data to f32
before widening to f64. OSQP 1.1.1 and Clarabel 0.11.1 update their
respective models in sequence. Both receive the same QPs that jkopt
attempted, including its capped solves. This measures solve quality,
with no wall-clock cutoff or claim about peer closed-loop performance.

Each solver gets a 256-iteration cap and its native 1e-4 tolerances.
Iterations and stopping tests differ. For each success the common f64
check requires maximum absolute bound violation, stationarity error and
complementarity product each at most 1e-3. It reconstructs variable
prices for jkopt at clipped endpoints. All 2,380 attempts per arm count
in the denominator.

| Trace | jkopt checked | OSQP checked | Clarabel checked | All three checked |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 2379 | 2379 | 2380 | 2379 |
| Robust | 2377 | 2379 | 2380 | 2377 |

[Full counts and errors](results/robust-solvers.jsonl) include one OSQP
iteration limit and one reported success above the check threshold
(0.00110). All four jkopt misses reached the cap. On shared checks,
the largest absolute objective differences from jkopt were 0.000143 for
OSQP and 0.000919 for Clarabel. First-action differences were at most
0.000252 and 0.00665 m/s² respectively.
