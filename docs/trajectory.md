# Joint trajectory optimization

Start with [two carts on a track](../examples/double_integrator.rs). Each cart
has position and velocity, and each command is an acceleration held for one
second. The rear cart tracks a faster waypoint. The example prints the
positions, gap and accelerations as the spacing constraint becomes active.

```sh
mise exec -- cargo run --locked --example double_integrator
```

The [flight controller](flight.md) uses the same Rust interface for nonlinear
point masses. It adds a role assignment LP, forecast management and an
independent check of physical clearance. A generic model supplies its own
agent ordering, topology and safety checks.

Use the [Python modeling interface](python.md#define-a-trajectory-model) to supply
the same callbacks from Python. Rust computes derivatives and solves the
trajectory problem.

## Define a model

Implement `jkopt::trajectory::Model` on a struct containing your parameters,
references and any graph edges. Store all agents in one joint state and use
one control frame per interval. In the cart example these are
$[p_0,v_0,p_1,v_1]$ and $[a_0,a_1]$. Each pair follows
$p'=p+v+a/2$ and $v'=v+a$.

| Callback | What to provide |
| --- | --- |
| `dynamics(k, x, u, next)` | Write every element of the next state for interval $k$, starting at zero. |
| `stage(k, x, u, next, terms)` | Add running costs, losses and rows on either endpoint and the command. |
| `terminal(x, terms)` | Add terminal costs, losses and final-state conditions. |

Use `terms.cost(value)` for a shared objective and `terms.loss(s, value)` to
accumulate loss for scenario $s$. With $S$ scenarios the objective is

$$
\phi(x_H) + \sum_{k=0}^{H-1} c_k(x_k,u_k,x_{k+1}) +
\max_{0\le s<S}\left[L_{H,s}(x_H)+\sum_{k=0}^{H-1} L_{k,s}(x_k,u_k,x_{k+1})\right].
$$

Zero scenarios omit the maximum. One scenario contributes directly.
For multiple scenarios a free scalar upper-bounds each total, so losses
can be negative. All scenarios share a control sequence. For distinct
state evolution under each scenario, include each copy in the joint state.

`terms.bound("spacing", next[2] - next[0], 1., f64::INFINITY)` requires
at least one unit of space at the next sample. Equal endpoints define an
equality. Keep row order, names and endpoints constant throughout the solve.
Sampled bounds alone give no intersample guarantee.

## Differentiation

Use `Dual` arithmetic to propagate derivatives through all callbacks.
A smooth function $g$ applied to $(v,d)$ must return $(g(v),g'(v)d)$.
Extracting only the value loses its derivative.

For $n$ decision variables, $p$ state components and $q$ controls per
interval, the reference path runs $n$ complete rollouts, seeding one
column at a time. The driver uses that path for $n < 24$ or $n < p + q$.
The [paired measurements](../benchmarks/trajectory.md) show how the
cost of assembling blocks affects short horizons.

For larger problems the driver evaluates a stage in each of its $p+q$
local directions. The first state is fixed and the terminal callback
has no controls. It chains the sparse transition partials forward into
constraint rows. A backward pass per objective or scenario total
accumulates contributions to the controls. At a multiple-shooting
boundary the preceding segment contributes to a continuity equation.
The new segment starts from an independent variable, so its adjoint
stops there. The backward pass carries a rounding correction across
stages to retain small derivatives when large contributions cancel.
It reuses the saved partials without calling the model again. If an
isolated stage total, local derivative or accumulated product overflows,
automatic selection retries the forward path. That path still rejects
inconsistent rows and nonfinite evaluations.

Alongside the output Jacobian, the driver keeps sparse transition and
cost partials across the horizon, local rows for one stage, sensitivities
for two adjacent states and $O(n+p)$ scratch space. For dense dynamics
over $H$ intervals, storing transition blocks alone can take
$O(Hp(p+q))$ entries. Each live state can depend on all controls in its
segment. Multiple shooting limits that dependence.

## Capture and clearance

Express each offset as the agent position minus the other position at the
same instant. Both positions may depend on the controls. In `terminal`,
`terms.capture("front arrival", &[x[2] - 5.], 0.15, 1e-6)` brings the
front cart within 0.15 of 5. For a moving reference, call `capture` in
`stage` when `k + 1` equals the chosen arrival step. Subtract the predicted
position at that step from the corresponding components of `next`.

Use `miss_distance` for a lower bound at one sample. To cover a window,
call `miss_distance_chord(name, start, end, radius, margin)` at every
interval in it. The helper bounds $a^T a$, $a^T b$ and $b^T b$ below by
the squared radius for relative offsets $a,b$. This covers the full
[linear chord](flight.md#separation-and-communication) and can exclude
a safe turn. A chord between two points inside a capture ball stays inside
by convexity.

Offsets must have the same positive dimension. Radii and margins must be
finite and nonnegative. The squared radius must be representable. The
margin tightens the bound in squared distance units, up to the slack of
an already feasible seed. The solver checks the tightened bounds again
on replay. Inspect the located row in a stopped result before using any
controls. Python exposes the same methods with a default margin of zero.

## Solve and check the result

Construct a `Trajectory` with an initial state, bounds for **one** control
frame, scenario count and shooting mode. Pass a finite, nonempty time-major
seed of $H$ complete frames to `solve`. The driver clips controls to their
boxes, propagates the seed and initializes all auxiliary variables.

* `Shooting::Single` propagates from the observation for all $H$ intervals.
* `Shooting::Multiple(length)` introduces an independent state at each
  interior multiple of `length`. Equality rows match adjacent segments.
  This shortens sensitivity chains at the cost of more variables and rows.
* `Method::Sqp` uses the existing quasi-Newton solver and line search.
* `Method::Scp(Device::Cpu)` solves each linearization within a box trust
  region. By default it compares predicted and actual decreases in the objective plus
  an absolute row penalty. Poor agreement shrinks the radius and good
  agreement expands it. On CPU the solver tries an active-set solve first
  with up to 128 variables and 256 rows. It can pass the same problem to
  `Solver::new_qp` with warm-started row multipliers, refine small steps
  and retry failed QPs with penalized slacks. Other devices start with
  the requested QP backend. Final checks use the original rows.

The SCP subproblem uses the convex quadratic model
$\nabla f^\top d + d^\top B d/2$, the original variable bounds shifted
to the current point, linearized row bounds and $\|d\|_\infty\le\Delta$.
The free epigraph coordinate, when present, has a scaled radius
$\Delta S$ with $S$ the initial absolute worst loss clamped between
one and the reciprocal square root of machine epsilon. SCP sets its
initial curvature to $1/S$ and omits this linear coordinate from
secant updates. It can raise the epigraph within the box to correct a
violated loss row, checking the same merit ratio. SQP gives each loss
row an initial penalty of at least 1.5 because the scenario prices sum
to $-1$ at stationarity.

Both methods use damped BFGS on small constrained models. A nonpositive
pivot triggers a local diagonal adjustment. Arithmetic overflow
can isolate a coordinate. Other blocks keep their curvature. SCP uses a
diagonal model above 128 variables. Its device applies to the double-precision
QP solve. Backend support depends on the build and hardware. Grids are
unsupported, and the synchronous WebAssembly API requires CPU execution.

Both methods default to `SqpGlobalization::Merit`. For problems with
rows, `solve_with_globalization(seed, method, settings, SqpGlobalization::Funnel)`
uses a [funnel and feasibility restoration](../benchmarks/nlp.md#funnel-acceptance).
It limits the sum of row violations and can temporarily put the original
objective aside when its linearized constraints are infeasible. Each
accepted restoration step consumes one iteration. The controller also
supports this option with adaptive shooting.

Check `report.status == SqpStatus::Converged` **and**
`report.violation <= settings.tolerance`. The KKT residual describes the
transcription. The driver also rolls controls forward from the observation
without resetting to shooting nodes. It returns these states and recomputes
the objective and active scenarios. The reported violation covers both
evaluations. `worst_row` gives the stage, row number, name and excess.
Constraint labels can be static strings or owned strings. In Rust,
`Violation.name` uses `Cow<'static, str>`. Call `name.as_ref()` to borrow it
as a string slice.
Terminal and scenario rows use stage $H$. A stopped solve can still return a
diagnostic iterate. Invalid dimensions or nonfinite evaluations can return
`SqpError` instead.

For feedback, apply one command from an accepted plan, obtain a fresh
observation and use `solution.shifted_controls()` for the next seed. The last
frame repeats. The driver retains no state between calls. See the
[flight cache contract](flight.md#feedback-and-failure) for a stateful example.
Neither method guarantees a global solution, a feasible plan or a hard deadline.

## Adaptive multiple shooting

Use `let (solution, changes) = problem.solve_adaptive(&seed, method, settings)?;`
on a `Trajectory` with `Shooting::Multiple(span)`. A single segment follows
the fixed solver. For multiple segments, each dense BFGS block covers the
segment controls and its free starting state, if present. This lets a step
update curvature in several segments independently.

The two decisions follow [Lampel and Sager, algorithms 1 and 2](https://optimization-online.org/wp-content/uploads/2026/03/Adaptive_Multiple_Shooting_Strategy.pdf).
The optimality measure here is the same projected KKT residual used to stop.

* If the next maximum row violation is at most 0.1 and the preceding
  residual exceeds 0.005, try replacing the shooting states with a
  rollout. Above 0.1 optimality residual, require a decrease in absolute
  penalty merit using the previous maximum multiplier magnitude. Closer
  in, require a smaller KKT residual under the new prices. Both checks
  also respect the original step acceptance rule. `changes.resets`
  counts accepted replacements.
* If the residual stalls below 0.005 and the Euclidean matching error
  divided by the node norm plus $10^{-16}$ is below 0.005, try single
  shooting. Keep the existing epigraph and guarded bounds, retain
  user and scenario prices, and map the curvature to $T^\top B T$ using the
  rollout derivative $T$. The reduced dimension must fit the dense limit
  and the tangent workspace must fit 1 MiB. A failed projection leaves
  the original layout intact. `changes.condensed_at` records the accepted
  step count at the switch.

The clock, iteration count and cancellation handle span both layouts.
The solver recovers eliminated prices from state stationarity and checks
the full transcription before reporting convergence. Forward replay still
determines the returned states.

## Measure repeated solves

```sh
mise exec -- cargo bench --locked --bench trajectory
```

The [harness](../benchmarks/harnesses/trajectory.rs) runs both CPU methods
on one, two and four agents crossed with one, two and four forecasts. It
compares fresh and persistent controllers on the same six scripted observations
per case, with a three-step horizon, a 250 ms cooperative budget per update
and default tolerances. The first call of each series is cold. Compare rows
with matching method, agent count, scenario count and tick. Check `seeded`,
accepted counts, costs and residuals before comparing iterations or elapsed
time. Failed calls remain in the TSV and invalidate the next seed.


Run the [paired seed and adaptive shooting panels](../benchmarks/trajectory-seeds.md)
for changing forecasts, longer horizons and a nonlinear pendulum.
