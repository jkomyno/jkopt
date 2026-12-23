"""Run device checks explicitly. Missing support must fail, never skip."""

import sys

import numpy as np

import jkopt


def verify(result, expected):
    assert result.status == jkopt.Status.OPTIMAL, result.status
    r = result.residuals
    assert max(r.primal, r.dual, r.gap) <= 1e-6
    np.testing.assert_allclose(result.x, expected, rtol=2e-5, atol=2e-5)


def check_flow(device):
    settings = jkopt.Settings(device=device)
    # The independent two-stage oracle and shapes from tests/flow.rs.
    rows = [[0, -6, 0, 0, 1], [0, 0, 1, 0, 1], [-7, 0, 0, 1, 0], [0, 0, -1, 1, 0]]
    for count, limit, demand in [(1, 0, 1), (23, 6, 7), (33, 32, 6), (3, 127, 12), (2, 32, 14)]:
        p = jkopt.Problem(
            [4, 7, 1, 2, 8] * count, np.kron(np.eye(count), rows),
            [-np.inf, demand, -np.inf, 1] * count, [0, demand, 0, 1] * count,
            var_upper=[1, 1, limit, 7, 6] * count, offset=-2,
        )
        switches = [5 * i + j for i in range(count) for j in (0, 1)]
        result = jkopt.solve_milp(p, switches, settings=settings, node_limit=1)
        assert result.method == f"fixed_charge_flow({device})", result.method
        assert result.nodes == 0
        costs = [
            4 + 2 * (s + 1) + s + 8 * (demand - s) + 7 * (s < demand)
            for s in range(min(limit, demand, 6) + 1) if demand - s <= 6
        ]
        if costs:
            assert result.status == jkopt.MilpStatus.OPTIMAL, result.status
            assert result.incumbent.objective == result.best_bound == min(costs) * count - 2
            assert result.incumbent.violation == 0
            cpu = jkopt.solve_milp(p, switches, node_limit=1)
            np.testing.assert_array_equal(result.incumbent.x, cpu.incumbent.x)
        else:
            assert result.status == jkopt.MilpStatus.INFEASIBLE, result.status

    # The GPU uses 1e9 as an unreachable cost. A path just below this
    # value must solve exactly. Reject sentinel collisions and unsafe sums.
    for cap, unit in [(20000, 49999), (20000, 50000), (65535, 65535)]:
        p = jkopt.Problem(
            [unit, 0], [[1, -cap], [1, 0]], [-np.inf, cap], [0, cap],
            var_upper=[cap, 1],
        )
        if cap * unit < 1_000_000_000:
            result = jkopt.solve_milp(p, [1], settings=settings)
            assert result.method == f"fixed_charge_flow({device})"
            assert result.incumbent.objective == result.best_bound == cap * unit
        else:
            with np.testing.assert_raises(jkopt.InvalidProblemError):
                jkopt.solve_milp(p, [1], settings=settings)
    print(f"{device} fixed-charge flow checks passed")


def exercise(device, precision):
    settings = jkopt.Settings(
        device=device, precision=precision, tolerance=1e-6, iteration_limit=5000, check_every=32
    )
    # Partial workgroups, repeated updates and a known optimum.
    p = jkopt.Problem(-np.ones(129), np.eye(129) * 3, [-np.inf] * 129, [1] * 129)
    solver = jkopt.Solver(p, settings, method="pdhg")
    verify(solver.solve(), np.full(129, 1 / 3))
    assert solver.solve().iterations == 0
    solver.set_objective(np.ones(129))
    verify(solver.solve(), np.zeros(129))
    if ":" not in device:
        q = jkopt.Problem([-4, -5], np.empty((0, 2)), [], [], quadratic=[[2, 1], [1, 2]])
        verify(jkopt.Solver(q, settings, method="pdhg").solve(), [1, 2])
        cone = jkopt.Problem(
            [1], [[1], [0], [0]], [-np.inf] * 3, [np.inf] * 3,
            cones=[jkopt.SecondOrderCone(0, [0, 3, 4])],
        )
        verify(jkopt.Solver(cone, settings, method="pdhg").solve(), [5])
        # Match the ill-conditioned cone and warm bound edit from tests/conic.rs.
        narrow = jkopt.Problem(
            [1, 1, 0], [[1, -1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]],
            [0.002, -np.inf, -np.inf, -np.inf, 1], [0.002, np.inf, np.inf, np.inf, 1],
            var_lower=[-np.inf] * 3, cones=[jkopt.SecondOrderCone(1, [0, 0, 0])],
        )
        solver = jkopt.Solver(narrow, jkopt.Settings(
            device=device, precision=precision, tolerance=1e-8, iteration_limit=20000,
        ), method="pdhg")
        result = solver.solve()
        verify(result, [250.001, 249.999, 1])
        assert abs(result.objective - result.dual_objective) < 1e-6
        solver.set_var_bounds([-np.inf, 300, -np.inf], [np.inf] * 3)
        verify(solver.solve(), [300.002, 300, 1])
    print(f"{device} {precision} device checks passed")


for backend in sys.argv[1:]:
    if ":" not in backend:
        check_flow(backend)
    exercise(backend, "f32")
    if backend.startswith("cuda"):
        exercise(backend, "f64")
