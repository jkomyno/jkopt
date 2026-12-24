# Python API

The core `jkopt` package depends only on NumPy (`numpy>=1.26`). PyTorch and
CVXPY are optional extras.

## Install

```sh
pip install jkopt
pip install "jkopt[cvxpy]"   # CVXPY backend (JKOPT)
pip install "jkopt[torch]"   # PyTorch QuadraticLayer
pip install "jkopt[scipy]"   # SciPy sparse helpers
```

The default wheel includes the `direct` and `wgpu` features
(`jkopt.has_direct() == True`, `jkopt.has_wgpu() == True`), providing
`Solver(..., method="direct")`, LP/QP sensitivities, and GPU execution on Apple
Silicon (Metal), Vulkan, and DirectX 12 (`Settings(device="wgpu", precision="f32")`).

For NVIDIA CUDA GPUs, install the separate `jkopt-cuda` wheel instead of
`jkopt`:

```sh
pip install jkopt-cuda
```

## Plan coordinated flight

The [flight notebook](../examples/notebooks/04_multi_agent_flight.ipynb)
calls the native [trajectory controller](flight.md) from Python. If your
wheel predates `jkopt.flight`, install the current checkout with `pip install .`.

```python
import numpy as np
from jkopt.flight import Controller

controller = Controller(method="sqp")
states = np.zeros((1, 4))
paths = np.array([[[[0., 0.]]], [[[2., 0.]]]])
plan = controller.step(states, paths)
np.testing.assert_allclose(plan.inputs[0, 0], [1., 0.], atol=1e-6)
print(plan.roles, plan.cost, controller.last_report().active_scenarios)
```

State columns are `x, y, speed, heading`. Forecast axes are scenario,
future interval, role and coordinate, starting one interval ahead. The
controller accepts `links=[(i, j, range)]` at construction and
`discs=[(x, y, radius)]` at each step. Set `method="scp"` for the CPU
trust-region path and `segment=2` to split the horizon every two intervals.

`plan.inputs` holds thrust and turn rate in time and agent order.
`plan.states` contains the corresponding end states. Apply only the first
frame, then call `step` again with fresh observations. Use `warm_start()`
to inspect a copy of the shifted commands and `reset()` after changing agent
identities. A native time limit in seconds and a `jkopt.Control`
handle are optional. Input conversion occurs outside that budget.
`InvalidProblemError` and `SolverError` clear the seed. A stopped solve can
leave diagnostics in `last_report()`. The controller exposes forward solves
only. LP/QP sensitivity and PyTorch differentiation remain separate APIs.

The same API accepts `flight.State`, `flight.Scenario`, `flight.Link` and
`flight.Disc` objects. `plan.steps` pairs inputs with predicted states by
interval. Create `model = flight.Model()` and use `model.advance(state, command)`
to propagate a `flight.Input`. For a new observation, call
`model.estimate(previous, position)`.
Pass `**model._asdict()` to `Controller` to share model parameters.

## Define a trajectory model

Implement the [trajectory callbacks](trajectory.md) with dual-number arithmetic.
Here a cart moves toward position one over two intervals.

```python
import numpy as np
from jkopt import trajectory

class Cart(trajectory.Model):
    def dynamics(self, k, x, u):
        return [x[0] + x[1] + u[0] / 2, x[1] + u[0]]

    def stage(self, k, x, u, next_state, terms):
        terms.cost(u[0].square() / 2)
        terms.bound(f"speed {k}", next_state[1], -2, 2)

    def terminal(self, x, terms):
        terms.cost((1 - x[0]).square() / 2)

problem = trajectory.Trajectory(Cart(), [0, 0], [-1], [1])
result = problem.solve([0, 0], method="sqp")
assert result.report.status == "Converged"
np.testing.assert_allclose(result.controls, [3/7, 1/7], atol=2e-6)
print(result.states, result.report.violation, result.shifted_controls())
```

The bounds cover one control frame. The flat time-major seed determines the
horizon. Use `segment=k` for multiple shooting and `method="scp"` to select
sequential convex programming. SCP accepts a double-precision QP `device`.
For a minimax objective set `scenarios=n` and add `terms.loss(index, value)`
for each scenario. Keep callback shapes, labels and bounds fixed across
evaluations. A `Terms` object expires when the callback returns.
Use `Dual.square()` and `Dual.sin_cos()` to preserve derivatives.

## Solve team escape games

See the [three-corridor example](games.md#try-three-corridors) for
`jkopt.game.routes`, `Game.solve`, joint policy sampling and `Game.score`.
Install the current checkout with `pip install .` if your wheel predates
these modules.

## Matrix and session API

```python
import math
import numpy as np
import jkopt

problem = jkopt.Problem(
    objective=[-1.0, -2.0],
    constraints=np.array([[1.0, 1.0], [1.0, 3.0]]),
    row_lower=[-math.inf, -math.inf],
    row_upper=[4.0, 6.0],
    var_lower=[0.0, 0.0],
    var_upper=[math.inf, math.inf],
)

solver = jkopt.Solver(problem, jkopt.Settings(tolerance=1e-8), method="simplex")
sol = solver.solve()
assert sol.status == jkopt.Status.OPTIMAL
print(sol.x, sol.objective, solver.basis())
```

`constraints` accepts a 2D NumPy array, a `(row_ptr, col_idx, values)` CSR
tuple, or any `scipy.sparse` matrix (copied without mutating caller inputs,
with duplicates summed and indices sorted).

Returned solution arrays (`sol.x`, `sol.y`, `milp.incumbent.x`) are cached,
read-only NumPy arrays backed directly by the Rust `Vec<f64>` allocation (zero
copy on transfer and repeated access).

## High-level `Model` API

```python
import jkopt

m = jkopt.Model("diet")
x = m.add_var(lb=0.0, ub=4.0, name="x")
y = m.add_var(lb=1.0, ub=7.0, name="y")
m.add_range(5.0, x + 2 * y, 15.0, name="r1")
m.add_constr(3 * x + 2 * y >= 6.0, name="c2")
sol = m.minimize(x + y, method="simplex")
print(m.val(x), m.val(y))
```

`Model` also supports quadratic objectives (`QuadExpr`), binary/integer
variables (`vtype="B"` / `"I"`), `add_indicator(bin_var, value, constr)`, and
`add_soc(upper, vector)`.

Variables and expressions track their owning model; mixing variables from two
different models raises `InvalidProblemError`. Cached `var.x` and `constr.dual`
values are cleared whenever the model changes or a solve is not optimal.

## CVXPY backend

```python
import cvxpy as cp
from jkopt.cvxpy import JKOPT

x = cp.Variable(2, nonneg=True)
prob = cp.Problem(cp.Minimize(-x[0] - 2 * x[1]), [x[0] + x[1] <= 4, x[0] + 3 * x[1] <= 6])
prob.solve(solver=JKOPT(), eps=1e-8)
print(prob.status, x.value)
```

Pass `jkopt_method="simplex"` (not `method=`, which CVXPY reserves) to select
a specific solver method.

## Differentiable LP/QP sensitivities (`diffcp`-style)

```python
import numpy as np
import jkopt

sol, jvp, vjp = jkopt.solve_and_derivative(problem, jkopt.Settings(tolerance=1e-10))
dp = jkopt.ProblemTangent.zeros(problem)
ds = jvp(dp)
grad = vjp(jkopt.SolutionTangent.zeros(problem))
```

Raises `NonDifferentiableError` when the solution is not optimal, not unique,
or degenerate. Malformed tangent shapes raise `InvalidProblemError`.

## PyTorch differentiable layer

See [docs/research.md](research.md) for `QuadraticLayer`, `torch.compile`,
inequality projections, and GPU usage.
