# Static plans and closed-loop MPC

From the repository root, run the 200 Hz simulation on the host.

```sh
mise exec -- cargo run --locked --release -p jkopt-embedded --example mpc
```

The example prints one JSON record per flight. Only the host harness uses
`std`. The solver keeps its plan, workspace and persistent state in fixed
arrays. Each axis has its own warm start and shares the same static plan.

See [robust MPC](../benchmarks/robust-mpc.md) for disturbance sweeps,
deadline measurements and replay against OSQP and Clarabel.

## Generate a plan offline

```sh
mise exec -- cargo run --locked --example emit_plan -- embedded/examples/mpc/axis.qps 0.24 10.0 > /tmp/axis.rs
diff -u embedded/examples/mpc/axis.rs /tmp/axis.rs
```

Use a continuous MPS or QPS model and supply the primal and dual steps.
Compile the output as a Rust module alongside a dependency on
`jkopt-embedded`. [The example](examples/mpc/main.rs) binds `PLAN` to an
`Mcu` and overrides the changing parts of `INPUTS` each frame. The compiler
checks the CSR layout and Hessian symmetry and constructs the transpose.

The emitter converts maximization to minimization and omits the constant
objective offset. It rejects integer and indicator models, f32 overflow,
nonzero values that round to zero, and intervals that collapse on conversion.
MPS and QPS cover LPs and QPs with box rows. For affine Lorentz cones,
use the [conic input format](#regenerate-the-cone-plan). Check convexity,
step stability and rounding error for each new model.

## Verify waypoint guidance on the host

```sh
mise exec -- cargo run --locked --release -p jkopt-embedded --example guidance
```

[The guidance example](examples/guidance/main.rs) prints one JSON record per
case. It chooses a planar displacement (x, y) toward (4, 3) and minimizes
the remaining distance t. Three Lorentz cones encode the problem.

| Constraint | Meaning |
| --- | --- |
| t ≥ ‖(x − 4, y − 3)‖₂ | Distance to the waypoint |
| 2 ≥ ‖(x, y)‖₂ | Actuator limit |
| x − clearance ≥ ‖y‖ | Stay inside the allowed approach cone |

The allowed cone conservatively excludes directions outside the corridor.
It models one displacement with ideal actuation. It does not check a
continuous trajectory around arbitrary obstacles.

With clearance 0.25, the optimum is (1.6, 1.2, 3). The static f32 solve
uses tolerance 1e-6 and a 1,024-step cap. Before publishing, the host
compares the command with an independent f64 solve and recovers prices
from the static iterate using [SocpCertificate](../src/pdlp/socp_certificate.rs).
It requires the original command to pass unchanged. The verifier checks
primal and dual feasibility with outward rounding on the f64 model and
requires an objective interval of width at most 1e-4.

With clearance 3, the last two cones require both x ≤ 2 and x ≥ 3.
The iteration limit alone leaves feasibility unknown. A separate f64
solve recovers a separating ray from changes in dual iterates. The host
checks it on the blocked model and rejects it on the original model.
The session retains its previous point. The demo withholds the command
because the new constraints exclude that point.

[Recorded output](../benchmarks/results/embedded-guidance.jsonl) includes
the dual vector, objective bounds and separating ray. The [conic tests](../tests/conic.rs)
cover corrupted witnesses and mixed box and cone rows.

### Regenerate the cone plan

```sh
mise exec -- cargo run --locked --example emit_plan -- embedded/examples/guidance/waypoint.cone 0.4 0.4 > /tmp/guidance.rs
diff -u embedded/examples/guidance/plan.rs /tmp/guidance.rs
```

The `.cone` extension selects the existing [benchmark input format](../benchmarks/harnesses/cblib.rs).
Write the variable, row, nonzero and cone counts on the first line.
Then give one line per variable (`cost lower upper`), row (`lower upper`),
nonzero (`row column value`) and cone (`first_row offset...`), in that order.
Indices start at zero. Use `-inf inf` for cone row bounds. The offset count
sets the block length. See [waypoint.cone](examples/guidance/waypoint.cone).

## Check an integer point from a host

For a fixed plan, pass the host point and zero-based integer columns to
[`Mcu::integer_feasible`](src/kernel.rs). The checker uses the plan's
normalized primal tolerance for bounds and cones. It requires each designated
coordinate to be integral in the stored precision. Check that the conversion
to that precision preserved the integer values. The host still owns the
[integer search and objective bound](../benchmarks/misocp.md).
The [host allocation test](tests/no_alloc.rs) covers this check.

## Stopping and fallback

`StaticSolver::solve` with `Mcu` checks the warm point and every completed
iteration, including the last allowed one. The normalized primal, dual and
complementarity measures must each be at most the tolerance. An unchanged
problem can take zero steps. The tolerance does not bound coordinate error.
Direct `Mcu::run` calls retain fixed iteration counts, subject to deadline
and arithmetic errors.

A zero tick budget interrupts the solve. The session checks the clock again
after the acceptance callback. A failed solve preserves the previous accepted
point, which may be infeasible under new inputs. The example applies a new
command only when all three axes finish within one shared 5 ms budget.
The controller also checks the next velocity and reserves room to stop
before the fence. On a timeout, iteration cap or failed stopping check,
it brakes each axis at up to 2 m/s² until stationary. The last step cancels
the remaining velocity in one frame. A 1 mm margin covers rounding and
the extra distance of that partial step (at most 2 × DT² / 8, or 6.25 µm).
This assumes the initial state is stoppable, ideal attitude control and
a working 200 Hz fallback loop even when the solver misses its deadline.
It provides no flight safety guarantee.

## Model and measurement

A 1 kg quadrotor starts at rest at the origin. Every four seconds its target
changes, first to (1, -0.5, 0.75) m, then (-0.75, 1, 0.25) m, then home.
Each axis predicts three constant-acceleration blocks of 0.2 s. The plant
applies only the first 5 ms before replanning. With block length h, the
position and velocity updates are p + hv + h²a/2 and v + ha.

[The condensed QP](examples/mpc/axis.qps) minimizes half the sum of
40(p - target)² + 2v² + a² over the three stages, using end-of-block
states. The first three rows constrain position to ±2 m and the last
three constrain velocity to ±1.5 m/s. Bounding each acceleration by
±2 m/s² keeps total thrust below 12.2 N and tilt below 20 degrees at
9.81 m/s² gravity. The harness independently measures all four limits
on the simulated trajectory. For these matrices the Condat-Vu step
condition holds because 1/0.24 ≈ 4.167 exceeds half the largest absolute
Hessian row sum plus 10 times the squared Frobenius norm of the constraint
matrix (1.204 + 10 × 0.2584).

Each sample starts before the first axis updates its objective and bounds
and ends after command extraction. It includes clock polling and residual
checks. Plant integration, logging and sorting are outside the timer.
The simulation runs without sleeping. Compare every frame against 5 ms,
including the first cold frame. Require zero deadline misses, fallbacks and
observed constraint violations, and 3D position RMS below 0.8 m over all
2,400 frames including waypoint changes. Use the spread across five fresh
processes to judge timing variation.

## Host measurements before the braking check

[Five release runs](../benchmarks/results/embedded-mpc-m1-pro.jsonl) on an
Apple M1 Pro with macOS 27.2.1 and Rust 1.100.0 produced the following results.
The clocks were unpinned. The serial loop used about 30 ms of user CPU
in a separate 30 ms wall-clock run with `/usr/bin/time -lp`. Timing includes
other host activity and scheduling noise. No MCU was attached.

| Measure | Observed value |
| --- | ---: |
| Median of run medians | 10.250 µs |
| Range of run medians | 10.250 to 10.416 µs |
| First frame | 38.250 to 41.583 µs |
| Range of run maxima | 174.750 to 178.041 µs |
| Deadline misses, capped solves, fallback frames | 0 in 12,000 frames |
| Peak iterations per axis | 216 of 256 |
| Largest accepted residual | 0.0000999934 at tolerance 0.0001 |
| RMS position error | 0.697 m |
| Maximum excess over position, speed, thrust or tilt limits | 0 in each unit |

Each run took 39,900 iterations across 7,200 axis solves. Warm starts
carry across frames within a run. The maximum is a sample observation.
It gives no worst-case execution bound for a controller.

To collect another five records after building the release example, run

```sh
for run in 1 2 3 4 5; do target/release/examples/mpc; done > /tmp/embedded-mpc.jsonl
```

## Host trajectory and control experiments

```sh
mise exec -- cargo run --locked --release -p jkopt-embedded --example guidance -- --trajectory
mise exec -- cargo run --locked --release -p jkopt-embedded --example mpc -- --noise
mise exec -- cargo run --locked --release -p jkopt-embedded --example mpc -- --tune
mise exec -- cargo run --locked --release --example tune_tracking
```

The [trajectory](examples/guidance/trajectory.rs) solves a four-leg SOCP
on each side of a disk. It then rounds each corner with a quadratic Bézier
turn lasting 0.8 s. Each four-second path has continuous velocity. The
example checks the 1.5 m/s speed limit, 1.5 m/s² acceleration limit and
clearance over every straight and turn. Acceleration can jump at joins.
The JSON lines include a corridor sign and either a segment or a turn.

The [noise sweep](examples/mpc/noise.rs) runs the existing robust plan on
eight generated routes. The controller receives only the goal 100 ms ahead.
Both estimators use the same positions and start at rest. The two-sample
difference estimates velocity. The nine-sample moving horizon fits position
and velocity by least squares over up to 40 ms of observations. Tracking
and limits use the true simulated state. Timing includes estimation.

The optional `--tune` sweep limits how fast the preview target moves on
each axis. It runs the embedded plan with a deterministic clock, chooses
the lowest mean RMS error among settings with no observed limit violations
on training routes, then scores the original and selected settings on
held-out routes. See the [tracking tradeoff](../benchmarks/problems.md#embedded-control).
Use `--noise` for host timing.

The [training example](../examples/tune_tracking.rs) uses a separate f64
open-loop model with one axis, 20 acceleration commands and soft position
targets. It checks the gradient against a centered difference, learns
one shared penalty and tries a more conservative penalty calibrated on
the largest amplitude and highest frequency together. Each result includes
the count of steps over the speed or acceleration limit. The embedded
controller weights are unchanged.

See [measurements and failure cases](../benchmarks/speed.md#control).
