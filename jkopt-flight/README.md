# Spatial flight simulations

Run a five-tick simulation with two joint forecasts. The CSV includes all
three planned stages at every tick.

```sh
mise exec -- cargo run --locked --example flight3d -- --csv
mise exec -- cargo test --locked -p jkopt-flight
```

The existing [planar controller](../docs/flight.md) remains available as
`jkopt::flight`. Use `jkopt_flight` for motion in three dimensions. It calls
the same [trajectory solver](../docs/trajectory.md) and checks each command
against the observations before returning a plan.

## Coordinates and limits

A state holds position in metres, speed, heading and pitch. The model
applies a constant thrust per unit mass and two angular rates for one
interval of length $h$. With quadratic drag $c$, the step is

$$
v'=v+h(a-cv^2),\quad \theta'=\theta+h\omega,\quad \phi'=\phi+h\nu,
$$

$$
p'=p+hv'(\cos\phi'\cos\theta',\cos\phi'\sin\theta',\sin\phi').
$$

Speed and thrust have lower bounds of zero. The model caps each angular
rate separately. Absolute pitch stays below a right angle so a moving
sample has an observable heading modulo a full turn. A stationary sample
retains both previous angles because displacement cannot reveal rotation
at rest. A purely vertical measurement is invalid. When an estimate
exceeds a speed or pitch limit, the estimator uses the limit only if
that motion reproduces the observation within roundoff. The unclipped
`Model::advance` can produce a negative speed for coarse drag steps.
`Controller::replay` rejects that result.

With `Controller::step`, each agent gets a distinct role. The LP minimizes the sum of
worst first-frame squared distances in all three coordinates. The local
trajectory solve minimizes the largest cumulative tracking loss over the
supplied joint forecasts plus squared command effort. The controller
checks both endpoints of each link and the closest point of each relative
chord against the required separation and stationary spheres. These checks
assume linear motion between samples.

## Matched controller measurements

```sh
mise exec -- cargo bench --locked --bench trajectory -- --dimensions
```

The [raw rows](../benchmarks/results/flight-dimensions.tsv) use the
workspace based on `9a13ead` with the spatial controller added, Rust 1.100
and one CPU thread on an Apple M5 Pro. Each row times one cold SQP call
with one forecast, three stages, tolerance 1e-6 and a 250 ms budget.
The spatial case inclines the planar track by 0.3 radians. Seven pairs
alternate call order. All 42 calls passed replay, had zero reported
violation and matched the paired cost within 1e-6. Times include
assignment and replay. The comparison does not isolate a single solver
phase.

| Agents | Planar median in µs (range) | Spatial median in µs (range) |
| ---: | ---: | ---: |
| 1 | 36 (32 to 322) | 78 (74 to 144) |
| 2 | 129 (123 to 257) | 258 (248 to 278) |
| 4 | 449 (394 to 549) | 931 (817 to 1085) |

## Forecasts and repeated solves

`motion::Body` predicts constant velocity, constant acceleration and
horizontal turns. A turn at rate $w$ rotates the horizontal velocity by
$wh$ and integrates the circular arc. A maneuver follows the initial
velocity until the declared zero-based onset interval. Vertical velocity
stays constant during a turn.

`motion::Sampler` draws a speed factor, signed rate and onset per body
from a local seeded stream. A forecast contains one frame per interval,
starting one sample ahead. Each frame separates roles from pursuers.
Identical joint forecasts retain all their draw indices in `labels`.
Generation accepts up to 256 draws and 262,144 positions before merging.
The forecast pursuers follow prescribed maneuvers. In the simulated world,
`Guidance::advance` instead reacts to observed relative motion each tick.
The acceleration is proportional to the closing speed and the rate of
change of the line of sight, with a magnitude limit.

```sh
mise exec -- cargo run --release --locked --example tracking -- 42
```

The [tick log](../benchmarks/results/flight-tracking.tsv) was recorded
on the same host with the motion module added to `1767ec0`. Four agents
track four roles turning at 0.04 rad/s with a sign change every 12 ticks.
The spatial roles also climb at 0.08 m/s. Two reactive pursuers provide
observations of nearest sampled distance. Tracking alone imposes no
miss distance. The example coasts in the simulation on a rejected tick
and records the rejection.

Each 0.4 s tick samples two joint forecasts of two intervals, with rates
up to 0.06 rad/s in magnitude and speed changes up to 1.5%. The controller
gets at most 80 SQP updates, a 1e-5 tolerance and a cooperative 2 s limit.
Only the first command is applied before the next observation.

| Controller | Accepted | Warm starts | Mean cost | Mean updates | Maximum violation |
| --- | ---: | ---: | ---: | ---: | ---: |
| Planar | 50/50 | 49 | 0.014446 | 7.72 | 5.21e-9 |
| Spatial | 50/50 | 49 | 0.014841 | 7.70 | 5.56e-9 |

## Different numbers of roles and agents

`Controller::step` requires one role per agent and returns a permutation.
`step_rectangular` accepts a common number of roles across all forecast
frames. The assignment LP matches exactly the smaller of the two counts.
Each agent and role row sums to one. The larger side also has one slack
variable per row. The controller checks all matches and slacks for
integrality, checks uniqueness and counts the matches before planning.

An unfilled role costs zero. Holding agent $i$ costs $R_i^2$ in the LP,
where $R_i$ bounds how far the agent could travel over $H$ intervals
if it used full thrust without drag or turning.

$$
R_i=h\sum_{k=1}^H \min(v_{\max}, v_i + kh a_{\max}).
$$

This favours assigning an agent with greater reach when first-frame
distances tie. Reach is an optimistic bound. Only the subsequent solve
and replay check feasibility. The LP penalty affects assignment alone.
The trajectory objective charges every `None` agent squared displacement
from its observation at each future sample, plus the same effort cost as
other agents. An empty role frame asks everyone to hold. An agent already
in motion can drift because thrust cannot be negative. Separation, links,
obstacles and all motion limits remain active.

## Miss distance during a replan

Use `Forecast::tracks` to prepend observations to each forecast's pursuer
positions. Pass all resulting tracks to `step_avoiding` along with the role
forecasts. The solver enforces the three
[relative chord coefficients](../docs/trajectory.md#capture-and-clearance)
against every track. It reserves up to the solver tolerance in squared
distance units and replays closest approach independently. These bounds
cover the supplied chords. A reactive pursuer may move differently in
the simulated world.

The [combined test](tests/evasion.rs) checks the first actual interval
against proportional navigation after each of 50 replans. Two agents
track the turning and climbing roles and two hold within 1 mm of their
starting positions. The test checks a 1 m miss distance against two
pursuers, two forecasts and the actual motion. It uses seed 42, then
increments the seed per tick, with the same horizon and limits as the
tracking comparison.

```sh
mise exec -- cargo test --locked -p jkopt-flight --test rectangular --test evasion
```
