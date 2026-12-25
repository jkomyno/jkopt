# Per-agent replanning

Use [`distributed::Planner`](src/controller/distributed.rs) to split a
square fleet's trajectory problem into one QP per agent. A single CPU
process runs these in sequence. The benchmark includes coordination,
assignment and physical replay. It excludes network traffic and latency.

```rust
use jkopt_flight::{Model, Scenario, State, distributed::Planner};

let mut fleet = Planner::new(Model::default(), vec![], Default::default())?;
let path = Scenario { positions: vec![vec![[1., 0., 0.]]] };
let plan = fleet.step(&[State::default()], &[path], &[], Default::default())?;
assert!(fleet.last_report().solves > fleet.last_report().sessions);
assert!((plan.steps[0].inputs[0].thrust - 1. / 1.1).abs() < 1e-5);
```

Supply one forecast position per role per future sample. Keep the agent
order stable and call `reset` after a gap. Each successful call shifts
the controls by one interval and repeats the last command to seed the
next solve. Failures discard that seed. The coordinator uses the
[same assignment LP](src/controller/assignment.rs) as the centralized
controller and merges identical forecasts before optimization.

## One linearization

For one agent, let $u$ collect its nominal controls and $x$ their
proposed changes. Propagate the dynamics once, then differentiate each
command from its first affected sample onward. Write $p$ for the stacked
positions and $J$ for their control Jacobian. The model uses $p+Jx$.
If $w$ is the effort weight and $t_0$ the first forecast, the local
gradient and Gauss-Newton Hessian are

$$
g = 2J^T(p-t_0) + 2wu,\qquad B = 2J^TJ + 2wI.
$$

All forecasts give the same $B$. Subtracting the first forecast's loss
leaves one affine difference for each other forecast. The coordinator
sums each difference over the agents before taking the maximum, including
the zero difference. A separate maximum per agent would allow different
agents to select incompatible forecasts.

The coordinator linearizes link upper bounds and the Bernstein
coefficients for pairwise and obstacle clearance. A feasible row
reserves up to $\epsilon/n$ in squared distance, where $n$ counts
agents and $\epsilon$ is the requested tolerance. This distributes the
numerical allowance across agents. It gives no general cost error bound.
Each control change stays in a trust region of radius 0.25 in that
control's units. A linearized inequality $a^Tx\le b$ is redundant if
$0.25\lVert a\rVert_1 < b$. The agent uses its tighter actuator and trust
bounds to screen linearized speed and pitch rows in the same way.

## Consensus and acceptance

The [ADMM](https://web.stanford.edu/~boyd/papers/admm_distr_stats.html)
split uses one local vector $x$, a coordinated copy $z$ and scaled
multiplier $y$. Each outer linearization constructs one `Solver` session
per agent. Each round solves for a correction $d$ to the previous $x$.
Set $D_{jj}=\sum_k|B_{jk}|$, with zero off-diagonal entries. The QP has
diagonal Hessian $D+\rho I$ and linear term

$$
g + Bx + \rho (x-z+y).
$$

This adds the nonnegative proximal term $d^T(D-B)d/2$ by diagonal
dominance. The correction vanishes at a fixed point. Each round
updates the objective, variable bounds and any remaining row bounds
in correction coordinates. For a row $l\le Ax\le h$, the shifted
bounds on $Ad$ are $l-Ax$ and $h-Ax$. The matrices stay fixed through
all rounds of that linearization. A diagonal box QP can finish without
any iterative solver steps.

The coordinator projects $x+y$ onto the shared halfspaces with a
penalty for the maximum loss difference. Dual coordinate updates
adjust one inequality multiplier or move weight between two forecasts.
A projection of $-g/\rho$ also initializes the multipliers when geometry
rows remain. This helps when a shared bound lies close to a local bound.
Finally, update $y$ by $x-z$.

The maximum absolute disagreement must fall to $0.02\epsilon/n$.
The sum of $\rho\lVert\Delta z\rVert_\infty$ and the largest
$\lVert(D-B)d\rVert_\infty$ must fall to
$0.02\max(\epsilon,\lVert x\rVert_\infty)$. This allows less work on
large proposals and tightens the dual test near convergence.
The final change must satisfy $\lVert x\rVert_\infty\le\epsilon$.
The controller tries the proposed change even when it is small. A small
control change can remove a large tracking error over a long interval.

Every accepted update must pass replay with the nonlinear dynamics,
actuator, speed, pitch and link limits, closest chord distances and
all three Bernstein coefficients. The controller recomputes the worst
cost over the original forecasts. Once it has a feasible plan it accepts
only cheaper updates. Backtracking halves the step fraction down to
`step_tolerance`. This is a local method. Convergence of one linearized
problem does not guarantee a global optimum or feasibility of the next.

## Limits

Default settings allow 100 linearizations and 256 rounds each at penalty
one. Each projection has a 512-sweep cap and each local QP has a 10,000
iteration cap. The time limit is cooperative. A local session uses the
remaining allowance at construction. A later solve can run beyond the
deadline before the next check discards it. See `last_report` for work
completed or started before a stop.

With $m=3nH$ controls, $H$ intervals, $s$ forecasts, and $b$ equal to the
agent, sphere and link counts added together, the implementation bounds
$mHb$ and $ms$ at two million each and $ms\max(n,s)$ at 64 million.
These guards bound dense storage, assignment and forecast comparisons.
The [benchmarks](../benchmarks/trajectory.md#per-agent-replanning)
compare costs, limits and rejected answers under the same budgets.
