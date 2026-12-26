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

## From game routes to flight forecasts

`bridge::Bridge` borrows a [game](../docs/games.md) and its solution.
`sample([tagger_draw, runner_draw], locate)` takes one uniform draw per
team. Keep the two draws independent. Each picks a complete joint action,
preserving correlations among teammates. The returned `outcome` replays
the two choices with `Game::score`. The chosen team's routes supply one
role each. The `locate` function maps a square to finite coordinates.
Turn zero is the observation and turn one is the first forecast frame.

`support` converts each positive-probability action into a separate
scenario. To project an opponent of a different size, use
`support_mapped` with a function from controlled role to opponent member.
The trajectory controller minimizes the worst loss over these scenarios
without probability weights. It can reassign roles. The game's security
bound covers one commitment to the original discrete routes. Neither
reassignment, physical tracking nor replanning inherits that bound.

```sh
mise exec -- cargo run --release --locked --example corridors -- 42 32 > corridors.csv
mise exec -- cargo test --locked -p jkopt-flight --test bridge --test corridors
```

The [example](examples/corridors/simulation.rs) follows two taggers
through separate two-lane corridors. A gate prevents leaving the right
lane at the second fork. After each turn, the nearest legal destination
to the continuous state becomes the observed square. Runners follow the
sampled graph moves. Open-loop play applies all three controls from one
solve. Feedback rebuilds the menus from both teams' observed squares
with the remaining turn count and applies only the first command.
A menu is limited to eight routes. The largest game has 1,296 action
pairs and 20,736 units of enumeration work, below the solver limits of
one million and 64 million.

The [32 paired runs](../benchmarks/results/flight-corridors.csv) use
seeds 42 through 73 on `47aeb8b` with the bridge added. Each mode
completed all 96 intervals under a two-second cooperative limit per
flight solve. The first draw and first physical step match within each
pair. The CSV's `full_draw_damage` and `game_lower` describe the whole
game solved at `planned_at`. Only `contacts` and `tracking_cost` are
per-turn quantities. The cost includes effort and uses each mode's own
references.

| Mode | Mean observed contacts per run | Mean tracking cost per run |
| --- | ---: | ---: |
| Commitment | 3.0625 | 0.010310 |
| Replanning | 2.8750 | 0.024155 |

Observed contact totals differed in 19 pairs. These outcomes compare
two policies on this simulation. Separately, the discrete three-corridor
test checked every pure response against the lower bound of 2. In 16,384
seeded draws the mean was 2.0000 against the mixed policy and 1.9902
against a fixed joint response, within the test tolerance of 0.046875.

## Planar feedback

Use [the feedback grid](feedback.md) to compute heading-dependent capture
boundaries, inspect uncertain states and replay a two-player turn-limited
game. The example also compares four grid spacings with an analytic limit.

## Moving-horizon games

Use [the feedback game](gnep.md) when each player tracks its own goal.
The planar and spatial models share acceleration, spacing and terminal
constraints. The example compares continuous feedback, commitment and
repeated finite games with and without a velocity disturbance.

```sh
mise exec -- cargo run --release --locked -p jkopt-flight --example gnep > gnep.tsv
```

## Bounded replanning

[`onboard::Onboard`](src/controller/onboard.rs) runs CPU SCP on the
standard library. Supply a joint `Observation` with its age and quality,
one forecast role per agent, the current obstacles, and a closure
returning time left in this tick. The wall-clock limit is at most
`model.dt`. A later clock reading cannot extend an earlier deadline.
Call `reset` after a gap, skipped command or change in agent identity.

The `Policy` sets the age and quality gates, attempt cap and time
reserve. The session checks the following conditions on each tick.

1. Withhold all commands and clear the queue for stale or invalid
   observations, insufficient quality, or invalid initial geometry.
2. Replay the next unused command from the current state against the
   current obstacles, pairwise separation and links. If it fails,
   discard the queue. When no cached command remains, check a hold
   with zero thrust and angular rates. At rest this holds position.
   With positive speed only drag can slow the agent. A coarse drag
   update that would produce negative speed fails replay.
3. When time left exceeds the reserve, try a new plan. Check the
   clock before each outer trial and after replay. Only a converged,
   feasible and timely candidate replaces the queue.

Use `Report::selection` to decide what to apply. `Fresh` holds the
first command of a new plan. `Previous` holds a replayed command and
`Coast` holds the checked zero input. `Unavailable` means no command
may be applied from this report. `Report::stop` explains the planning
outcome separately, including sensor rejection, budget pressure,
deadline and solver failure. A single clear chord gives no guarantee
about later intervals.

`Trajectory::solve_bounded_scp` charges a trial whenever the solver
starts a trust-region subproblem. Rejected trials count. The ordinary
`solve` method still counts accepted updates. A trial can include an
elastic retry and polishing. Each SCP QP uses the existing 10,000
iteration limit. Setup, assignment, QPs, callbacks and replay allocate
or run between checks and can overrun a deadline. See the [host timing
study](../benchmarks/onboard.md) for observed misses and fallback use.

## Per-agent replanning

For square fleets, [`distributed::Planner`](distributed.md) shares one role
assignment and one worst-case objective across local QP sessions. It checks
the joint commands against the physical model before accepting an update.
The [paired measurements](../benchmarks/trajectory.md#per-agent-replanning)
include binding separation and link limits as well as a ten-step formation.

## Moving exclusion zones

Both `jkopt_flight::planar::Controller` and the spatial `Controller`
accept [disc tracks](../docs/flight.md#moving-exclusion-discs) through
`step_with_zones`. The planar controller still accepts stationary discs
and the spatial controller still accepts spheres. In three dimensions,
each additional disc excludes a vertical cylinder at every altitude.
Use `replay_with_zones` to check a spatial command at a selected interval.

```sh
mise exec -- cargo run --release --locked --example zones
mise exec -- cargo test --locked --test flight --test zones
```

The [four-tick example](examples/zones/simulation.rs) calls
`Grid::capture_zone` on the observed centre and its predicted positions.
For $H$ intervals, sample $k$ uses `cover_radius(H - k)` plus a positive
buffer. The game counts contact as capture and flight permits tangency.
The buffer must strictly increase each radius. The example uses 2 cm.
It replans from each new position and shortens the horizon to keep the
same terminal time.

The [free-steering grid](feedback.md#measurements) has 0.04 m radial
spacing. Its all-heading cover exceeds the analytic capture radius
by 0 to 8 cm across these five layers. This gives one disc per sample,
or eight extra rows in the first solve for one agent. The cover assumes
the fixed-speed game at sample times. The flight check covers the
interpolated discs on the supplied path. A change to that path or to
the game kinematics requires a new assessment.

In the [recorded run](../benchmarks/results/flight-zones.csv) the
agent starts at the origin heading along the positive x axis at 1 m/s.
The centre starts at (1.68, 1.80) m and travels west at 1.5 m/s.
Straight travel would end 12.58 cm inside the last padded disc. The
replanned path ends 0.98 cm outside it. The smallest clearance along
the chords is 2.56 mm, about 71% of the way through interval three.
The CSV reports endpoint clearance and contains both endpoint positions
and discs for independent interval checks.
