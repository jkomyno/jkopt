# Multi-agent trajectory optimization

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
solves the one-step game in Python and animates the Rust plans alongside
a zero-input comparison. To regenerate the commands for the replay, run

```sh
mise exec -- cargo run --locked --quiet --example flight -- --csv
```

Each row records one agent and stage of the plan at a given tick. Only
stage zero executes. The notebook includes the CSV so Colab users can
replay it without compiling Rust.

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
observations. The decision vector has $2Hn+1$ entries for $n$ agents.
The model supplies analytic derivatives to `solve_nlp`. SQP linearizes the
nonlinear constraints at each iterate. The returned cost uses the largest
replayed loss, including the effort penalty once.

This is a finite, open-loop approximation to a pursuit-evasion differential
game. Replanning adds feedback at sample times. The worst-case claim covers
only the supplied trajectories. SQP checks local first-order conditions.
It can stall at a stationary point. For example, at rest a small turn alone
cannot move an agent toward a role to its side. For an idle agent with an
all-zero starting sequence, the controller seeds a bounded first turn toward
the mean first-step role position.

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

## Feedback and failure

After a successful call, apply `plan.steps[0].inputs` for one sample.
The next call shifts the control sequence, repeats its last command and
recomputes the states and worst loss. A change in dimensions or an error
discards the warm start. Recreate the controller if agent identities change
or the sampling sequence breaks.

Set `SqpSettings::time_limit` to budget the update and use `Control` for
cancellation. The controller checks elapsed time before releasing a plan.
Allocation, model evaluation and solver setup can overrun a deadline.
The call has no hard real-time bound. A rejected update returns a typed
error without commands. The example stops the simulation on failure.
A real application needs an independent fallback, sensor validation and
a timing policy.

## Mathematica forms

[flight.wl](../examples/flight.wl) builds Wolfram Language expressions.
Load the file in Mathematica with the repository root as the working
directory. The example below has a one-step solution at thrust 1 and cost
11/10.

```wolfram
Get["examples/flight.wl"];
config = <|"dt" -> 1, "drag" -> 0, "maxThrust" -> 2, "maxTurn" -> 1,
           "maxSpeed" -> 10, "separation" -> 1, "effort" -> 1/10|>;
initial = {{0, 0, 0, 0}};
paths = {{{{0, 0}}}, {{{2, 0}}}};
Print[FlightAssignment[initial, paths, {{w}}]];
game = FlightProgram[initial, {{{a, 0}}}, paths, {1}, z, config, {}, {}];
Print[game /. {a -> 1, z -> 1}];
Minimize[game, {a, z}]
```

The substitution gives `{11/10, True}`. For any feasible command the worst
loss bounds every weighted average of the two losses. Choosing weights
$9/20$ and $11/20$ gives the lower bound

$$
z+a^2/10 \ge (9/20)a^2 + (11/20)(a-2)^2+a^2/10
= (11/10)(1+(a-1)^2).
$$

The feasible command attains this bound. The last line of the example
targets Mathematica. Mathics3 10.0.1 fails on this constrained `Minimize`
call. The tests check the substitution and polynomial identity independently.

`FlightStep` takes a state, a control pair, the period and drag coefficient.
`FlightEstimate` recovers a state from the previous state, the new position
and the period. `FlightShift` shifts a time-major sequence of commands.
`FlightAssignment` takes an agent-by-role matrix of decision variables.
`FlightProgram` takes time-major controls, fixed one-based roles, the
epigraph variable, configuration, links `{i,j,range}` and discs
`{{x,y},radius}`. Both programs return `{objective,constraints}`.
Rust indices start at zero. The symbolic forms use exact physical limits.
[flight_test.wls](../examples/flight_test.wls) checks the expressions by
substitution and can run with `wolframscript -file examples/flight_test.wls`.
