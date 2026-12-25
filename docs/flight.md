# Coordinated planar flight

Flight implements the [joint trajectory interface](trajectory.md). For a smaller
model with the same callbacks, see [two carts](../examples/double_integrator.rs).

The [Rust simulation](../examples/flight.rs) follows two moving roles for five
samples. At each sample the evaders can turn left or right. The controller
chooses one plan for both possible futures. The simulation applies the first
command and observes the positions after the worst turn.

```sh
mise exec -- cargo run --locked --example flight
```

The example prints a role permutation, the worst scenario index, the cost
and whether the solver started with commands from the previous plan.
The controller uses the default CPU build.

The [interactive notebook](../examples/notebooks/04_multi_agent_flight.ipynb)
solves the one-step game and calls the [Python binding](python.md#plan-coordinated-flight)
at every update. It verifies the returned plans and animates a comparison
with coasting. Wheels without `jkopt.flight` use saved plans. The Rust
example also accepts `--csv` for offline analysis.

## Motion and observations

The model describes level flight. Positions are in metres, angles in radians
and time in seconds. Each agent has position $p$, forward speed $v$ and
heading $\theta$. Thrust per unit mass $a$ and turn rate $\omega$ control the
continuous dynamics

$$
\dot p = v(\cos\theta,\sin\theta),\quad
\dot v = a - c v^2,\quad \dot\theta=\omega.
$$

For sample period $h$, `Model::advance` uses semi-implicit Euler steps

$$
v' = v+h(a-cv^2),\quad \theta'=\theta+h\omega,\quad
p'=p+hv'(\cos\theta',\sin\theta').
$$

The planner bounds thrust and speed between zero and their respective
maxima. It bounds the magnitude of the turn rate by `max_turn`. The step
function itself leaves inputs unclipped. A coarse step with substantial
drag can produce a negative speed and make a plan infeasible.

`Controller::step` accepts a slice of `State` estimates in stable agent
order. An external estimator can supply these directly. For noiseless
simulations, `Model::estimate` uses two consecutive positions to recover
speed and direction. It retains the previous heading at rest, when position
alone cannot reveal a turn.

## Assignment and the finite game

For games where both teams choose mixed strategies over routes, see
[team tag and escape](games.md). The flight controller optimizes against
a supplied set of motion scenarios.

Each `Scenario` contains one joint forecast. Its positions are indexed by
future step and role. All forecasts have the same positive horizon $H$ and
one role per agent. A role can represent an evader or a desired formation
position. Multiple roles can follow offsets from the same moving object.

Let $r^s_{kj}$ be the forecast of role $j$ at future step $k$ under scenario
$s$. The assignment LP uses the first forecast step.

$$
\min_{X\ge0} \sum_{ij} X_{ij}\max_s \|p_{0i}-r^s_{1j}\|^2,
\qquad \sum_j X_{ij}=1,\quad \sum_i X_{ij}=1.
$$

The controller accepts only a permutation and fixes it as $\pi$ for the
trajectory solve. An assignment that looks good one step ahead can be
suboptimal or infeasible over the horizon. The controller does not search
other permutations on failure.

For the fixed roles, the pursuers minimize the maximum tracking error over
the supplied evader strategies. A shared scalar $z$ bounds every joint loss.

$$
\begin{aligned}
\min_{a,\omega,z}\quad &z+\lambda\sum_{k,i}(a_{ki}^2+\omega_{ki}^2)\\
\text{subject to}\quad &
\sum_{k=1}^{H}\sum_i\|p_{ki}-r^s_{k,\pi(i)}\|^2\le z
\quad\text{for each }s.
\end{aligned}
$$

The effort weight $\lambda$ acts on raw control components. Choose units
and scales accordingly. Single shooting propagates the states from the
observations. The vector has $2Hn$ controls for $n$ agents. The driver adds
one epigraph variable for two or more distinct paths. It combines identical
forecasts for the solve and reports ties in the original order of indices.
The driver propagates analytic derivatives through the dynamics and rows.
Single shooting with SQP is the default. Use `with_shooting` to add multiple
shooting nodes or `with_method` to select trust-region SCP.
`with_globalization(jkopt::SqpGlobalization::Funnel)` selects
[feasibility restoration](../benchmarks/funnel.md) for either method,
including adaptive shooting. The default merit search and the funnel
use the same assignment, clearance margins and physical replay.
`with_adaptive_shooting(span)` enables [forward resets and a switch to
single shooting](trajectory.md#adaptive-multiple-shooting). Inspect
`last_adaptation()` to see which changes took effect.
The returned cost adds the effort penalty once to the largest replayed loss.

This is a finite, open-loop approximation to a pursuit-evasion differential
game. Replanning adds feedback at sample times. The worst-case claim covers
only the supplied trajectories. Both solvers check local first-order conditions
and can stall at a stationary point. At rest a small turn alone
cannot move an agent toward a role to its side. For an idle agent with an
all-zero starting sequence, the controller seeds a bounded first turn toward
the first future mean role position distinct from its current position.

## Separation and communication

A `Link` caps the distance between two agents. A `Disc` excludes a stationary
circle with radius including any desired clearance. Pairwise separation
applies to all agents, even those without a link. Zero separation disables
the pair constraint. Tracking roles are references. They do not automatically
create obstacles.

The discrete model interpolates positions linearly within each step.
For relative endpoints $b_0,b_1$ and interval fraction $t$,

$$
\|(1-t)b_0+t b_1\|^2 =
(1-t)^2\|b_0\|^2+2t(1-t)b_0^T b_1+t^2\|b_1\|^2.
$$

The three weights are nonnegative and sum to one. Requiring all three
coefficients to exceed or equal the squared clearance is sufficient and can
exclude feasible turns. Link range needs only endpoint checks. Rust reserves
a small numerical margin on physical rows during optimization and checks
the original limits on replay, including the closest point of each relative
segment. These checks cover the sampled model. A curved physical path can
depart from its chord.

## Moving exclusion discs

Keep using `step` for stationary discs. The Rust method
`step_with_zones(states, scenarios, discs, zones, settings)` adds one
[`Zone`](../src/flight/zone.rs) per moving disc. Supply $H+1$ samples
for an $H$-interval forecast. The first disc is the observation. Each
subsequent sample belongs to the same zone. Multiple tracks form a union.
A radius can be zero. Two successive zero radii impose no restriction
on that interval. The centres must be finite and the squared radii must
be representable. A moving track that invalidates a shifted plan causes
a cold start.

For relative positions $a,b$ and radii $r,s$ at the two ends of the
interval, the controller linearly interpolates both centre and radius.
The Bernstein coefficients of squared distance minus squared radius are

$$
a^T a-r^2,\qquad a^T b-rs,\qquad b^T b-s^2.
$$

The observation or the preceding endpoint supplies the first bound.
Each agent adds at most two guarded rows per interval and zone.
The controller checks the observation against sample zero alone.
A zone can enter a position an agent has vacated.

[`Zone::check_interval`](../src/flight/zone.rs) independently checks the
endpoints and the interior minimum of the quadratic. The closest point
to the centre can occur before a growing disc reaches the agent.
Call the three coefficients $A,B,C$. With $A,C$ nonnegative, the chord
is clear exactly when $B\geq 0$ or $AC\geq B^2$. To see why, write the
quadratic as

$$
((1-t)\sqrt A-t\sqrt C)^2 + 2t(1-t)(B+\sqrt{AC}).
$$

If the second term is negative, the quadratic dips below zero where
the square vanishes, or just inside the interval if an endpoint is tight.
Replay checks the signs of the products using the integer significands
and exponents of the supplied floating-point offsets and radii. Tangency
passes. This comparison preserves the values supplied to replay, including
any earlier rounding in the motion model or coordinate subtraction. The
[feedback example](../jkopt-flight/README.md#moving-exclusion-zones)
shows how to convert a grid that counts contact as capture.

## Feedback and failure

After a successful call, apply `plan.steps[0].inputs` for one sample.
The controller caches only the time-major thrust and turn pairs in agent
order. By default it drops the first frame and repeats the final one.
A one-step plan therefore repeats unchanged. `warm_start()` exposes this
shifted candidate. Each call
reassigns roles, initializes any idle turns and recomputes states, shooting
nodes and scenario costs. The number, order and content of forecasts can
change while preserving the seed. The controls remain indexed by agent
even if a role changes. A different agent count or horizon starts cold,
including changes that preserve the total number of controls.

Use `with_seed_policy(SeedPolicy::Gated)` to compare a fresh idle start
against both the shifted controls and the previous controls starting
at frame zero. The latter can fit observations and forecasts that
translate together. Idle turns use each distinct forecast once. The gate
rolls out each distinct candidate under the ordinary time limit and
discards any that fail physical replay. Among the candidates within one
solver tolerance of the smallest maximum guarded row violation, it
minimizes the tracking and effort cost plus the sum of absolute
violations. If all fail, the solver can still repair the cold start.

Check `last_seed()` for `Cold`, `Shifted` or `Previous`. Both kinds of
reuse set `plan.warm_started`. In the [paired measurements](../benchmarks/trajectory-seeds.md)
most of the savings came on ticks when the relative forecast repeated.

Every error discards cached controls. Call `reset()` after reordering agents,
changing identities or missing a sample. `last_report()` describes the latest
solver result, including stopped solves. It is empty after reset or a failure
before a result was available. Check the returned `Plan` for acceptance.
Replay and the final budget check can still reject a converged iterate.

Set `SqpSettings::time_limit` to budget the update and use `Control` for
cancellation. The controller checks elapsed time before releasing a plan.
Allocation, model evaluation and solver setup can overrun a deadline.
The call has no hard real-time bound. A rejected update returns a typed
error without commands. The example stops the simulation on failure.
A real application needs an independent fallback, sensor validation and
a timing policy.

## Lean verification

[Games.lean](../verification/Games.lean) proves the one-step minimax bound.
For the two endpoints 0 and 2, the epigraph satisfies $z \ge a^2$ and
$z \ge (a-2)^2$. Weighting these inequalities by $9/20$ and $11/20$ gives

$$
z+a^2/10 \ge (9/20)a^2 + (11/20)(a-2)^2+a^2/10
= (11/10)(1+(a-1)^2).
$$

The feasible command $a=1$, $z=1$ attains the lower bound. Lean also
proves that the three clearance inequalities imply clearance throughout
the interpolated chord. These are mathematical statements over the reals.
The Rust tests exercise the implementation and floating-point replay.
Run `mise run check-lean` for the proofs, axiom audit and negative controls.

## Forecasts and spatial tracking

The [flight workspace crate](../jkopt-flight/README.md) adds pitch, spherical
obstacles, seeded motion forecasts and a [tracking loop](../jkopt-flight/examples/tracking/main.rs).
Run `mise exec -- cargo run --release --locked --example tracking -- 42` to
compare 50 planar and 50 spatial updates with the same seed.
