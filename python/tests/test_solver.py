"""Tests for the jkopt matrix, session, MILP, modelling, and sensitivity APIs."""

from __future__ import annotations

import math
import threading
import unittest

import numpy as np

import jkopt


class TestSolverApi(unittest.TestCase):
    def _small_lp(self) -> jkopt.Problem:
        # minimize -x - 2y  s.t.  x + y <= 4, x + 3y <= 6, x, y >= 0
        # optimum at (3, 1), objective = -5
        return jkopt.Problem(
            objective=[-1.0, -2.0],
            constraints=np.array([[1.0, 1.0], [1.0, 3.0]]),
            row_lower=[-math.inf, -math.inf],
            row_upper=[4.0, 6.0],
            var_lower=[0.0, 0.0],
            var_upper=[math.inf, math.inf],
        )

    def test_lp_solve_and_update(self) -> None:
        problem = self._small_lp()
        solver = jkopt.Solver(problem, jkopt.Settings(tolerance=1e-8), method="simplex")
        sol = solver.solve()
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol.x, [3.0, 1.0], atol=1e-6)
        self.assertAlmostEqual(sol.objective, -5.0, places=6)
        basis = solver.basis()
        self.assertIsNotNone(basis)
        assert basis is not None
        self.assertEqual(len(basis[0]), 2)
        self.assertEqual(len(basis[1]), 2)

        solver.set_objective([-2.0, -1.0])
        sol2 = solver.solve()
        self.assertEqual(sol2.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol2.x, [4.0, 0.0], atol=1e-6)
        self.assertAlmostEqual(sol2.objective, -8.0, places=6)

    def test_infeasible_certificate(self) -> None:
        # x <= 1 and x >= 2
        problem = jkopt.Problem(
            objective=[1.0],
            constraints=np.array([[1.0], [1.0]]),
            row_lower=[-math.inf, 2.0],
            row_upper=[1.0, math.inf],
            var_lower=[0.0],
            var_upper=[math.inf],
        )
        sol = jkopt.Solver(problem, method="simplex").solve()
        self.assertEqual(sol.status, jkopt.Status.INFEASIBLE)
        self.assertIsNotNone(sol.certificate)
        assert sol.certificate is not None
        self.assertEqual(sol.certificate.kind, "infeasible")
        self.assertTrue(sol.certificate.verify(problem))

    def test_unbounded_certificate(self) -> None:
        # minimize -x  s.t.  x >= 0
        problem = jkopt.Problem(
            objective=[-1.0],
            constraints=(np.array([0], dtype=np.int64), np.array([], dtype=np.int64), np.array([])),
            row_lower=[],
            row_upper=[],
            var_lower=[0.0],
            var_upper=[math.inf],
        )
        sol = jkopt.Solver(problem, method="simplex").solve()
        self.assertEqual(sol.status, jkopt.Status.UNBOUNDED)
        self.assertIsNotNone(sol.certificate)
        assert sol.certificate is not None
        self.assertEqual(sol.certificate.kind, "unbounded")
        self.assertTrue(sol.certificate.verify(problem))

    def test_control_cancel_and_reset(self) -> None:
        problem = self._small_lp()
        control = jkopt.Control()
        control.cancel()
        self.assertTrue(control.is_cancelled())
        solver = jkopt.Solver(
            problem,
            jkopt.Settings(control=control),
            method="simplex",
        )
        sol = solver.solve()
        self.assertEqual(sol.status, jkopt.Status.INTERRUPTED)

        control.reset()
        self.assertFalse(control.is_cancelled())
        sol2 = solver.solve()
        self.assertEqual(sol2.status, jkopt.Status.OPTIMAL)

    def test_parse_mps_and_solve_milp_with_indicator(self) -> None:
        mps = """NAME gate
ROWS
 N obj
 L cap
COLUMNS
 x obj -1 cap 1
 z obj 4
RHS
 r cap 1
BOUNDS
 UP b x 3
 BV b z
INDICATORS
 IF cap z 0
ENDATA"""
        model = jkopt.parse_mps(mps)
        self.assertEqual(model.name, "gate")
        self.assertEqual(model.integer_columns, [1])
        self.assertEqual(len(model.indicators), 1)
        ans = model.solve_milp(node_limit=100)
        self.assertEqual(ans.status, jkopt.MilpStatus.OPTIMAL)
        self.assertIsNotNone(ans.incumbent)
        assert ans.incumbent is not None
        np.testing.assert_allclose(ans.incumbent.x, [1.0, 0.0], atol=1e-9)

    def test_model_lp_and_range(self) -> None:
        m = jkopt.Model("small_lp")
        x = m.add_var(lb=0.0, ub=4.0, name="x")
        y = m.add_var(lb=1.0, ub=7.0, name="y")
        c1 = m.add_range(5.0, x + 2 * y, 15.0, name="r1")
        m.add_constr(3 * x + 2 * y >= 6.0, name="c2")
        sol = m.minimize(x + y, settings=jkopt.Settings(tolerance=1e-8), method="simplex")
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        self.assertAlmostEqual(sol.objective, 2.75, places=6)
        self.assertAlmostEqual(m.val(x), 0.5, places=6)
        self.assertAlmostEqual(m.val(y), 2.25, places=6)
        self.assertAlmostEqual(x.x, 0.5, places=6)
        self.assertIsNotNone(c1.dual)

        with self.assertRaises(TypeError):
            _ = 5 <= x + 2 * y <= 15

    def test_model_qp(self) -> None:
        # minimize (x - 1)^2 + (y - 2)^2  s.t.  x + y <= 1, x, y >= 0
        # optimum at (0, 1)
        m = jkopt.Model("qp")
        x = m.add_var(lb=0.0, name="x")
        y = m.add_var(lb=0.0, name="y")
        m.add_constr(x + y <= 1.0)
        obj = (x - 1.0) * (x - 1.0) + (y - 2.0) * (y - 2.0)
        sol = m.minimize(obj, settings=jkopt.Settings(tolerance=1e-6))
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(m.vals([x, y]), [0.0, 1.0], atol=1e-3)

    def test_model_milp_indicator(self) -> None:
        m = jkopt.Model("ind")
        x = m.add_var(lb=0.0, ub=3.0, name="x")
        z = m.add_var(vtype="B", name="z")
        m.add_indicator(z, False, x <= 1.0)
        sol = m.minimize(-x + 4 * z)
        self.assertIsInstance(sol, jkopt.MilpSolution)
        self.assertEqual(sol.status, jkopt.MilpStatus.OPTIMAL)
        np.testing.assert_allclose(m.vals([x, z]), [1.0, 0.0], atol=1e-9)

    def test_model_socp(self) -> None:
        # maximize x  s.t.  ||x||_2 <= 1  =>  x = 1
        m = jkopt.Model("socp")
        x = m.add_var(lb=-math.inf, ub=math.inf, name="x")
        m.add_soc(1.0, [x])
        sol = m.maximize(x, settings=jkopt.Settings(tolerance=1e-6))
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        self.assertAlmostEqual(m.val(x), 1.0, places=3)

    def test_sensitivity_matches_build_feature(self) -> None:
        problem = self._small_lp()
        if not jkopt.has_direct():
            with self.assertRaises(RuntimeError):
                jkopt.solve_and_derivative(problem)
            return
        sol, jvp, vjp = jkopt.solve_and_derivative(problem, jkopt.Settings(tolerance=1e-8))
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        tangent = jkopt.ProblemTangent.zeros(problem)
        moved = jvp(tangent)
        np.testing.assert_allclose(moved.x, [0.0, 0.0], atol=1e-9)
        upstream = jkopt.SolutionTangent.zeros(problem)
        grad = vjp(upstream)
        np.testing.assert_allclose(grad.objective, [0.0, 0.0], atol=1e-9)

    def test_cross_model_expressions_rejected(self) -> None:
        a, b = jkopt.Model(), jkopt.Model()
        x, y = a.add_var(), b.add_var()
        with self.assertRaises(jkopt.InvalidProblemError):
            _ = x - y
        with self.assertRaises(jkopt.InvalidProblemError):
            a.add_constr(y <= 1.0)
        with self.assertRaises(jkopt.InvalidProblemError):
            a.add_soc(1.0, [y])

    def test_stale_values_cleared_on_infeasible_and_mutation(self) -> None:
        m = jkopt.Model()
        x = m.add_var(vtype="B")
        sol = m.maximize(x)
        self.assertEqual(sol.status, jkopt.MilpStatus.OPTIMAL)
        self.assertAlmostEqual(x.x, 1.0, places=9)

        m.add_constr(x >= 2.0)
        self.assertIsNone(x.x)
        sol2 = m.optimize()
        self.assertEqual(sol2.status, jkopt.MilpStatus.INFEASIBLE)
        self.assertIsNone(x.x)

        c = jkopt.Model()
        y = c.add_var()
        r = c.add_constr(y >= 2.0)
        c.add_constr(y <= 1.0)
        sol3 = c.minimize(y)
        self.assertEqual(sol3.status, jkopt.Status.INFEASIBLE)
        self.assertIsNone(y.x)
        self.assertIsNone(r.dual)

    def test_duplicate_add_vars_keys_rejected(self) -> None:
        m = jkopt.Model()
        with self.assertRaises(jkopt.InvalidProblemError):
            m.add_vars(["a", "a"], ub=1.0, obj=1.0)
        self.assertEqual(m.num_vars, 0)

    def test_invalid_inputs_and_overflow_time_limit(self) -> None:
        problem = self._small_lp()
        with self.assertRaises(jkopt.InvalidProblemError):
            jkopt.Solver(problem, jkopt.Settings(time_limit=1e30))

        with self.assertRaises(jkopt.JkoptError):
            jkopt.Problem([1.0], [[1.0]], [3.0], [1.0])

        with self.assertRaises(jkopt.InvalidProblemError):
            jkopt.Problem([1.0, 1.0], ([0, 1], [0.9], [1.0]), [2.0], [2.0])

        m = jkopt.Model()
        with self.assertRaises(jkopt.InvalidProblemError):
            m.add_var(vtype="B", ub=-math.inf)
        with self.assertRaises(jkopt.InvalidProblemError):
            m.add_var(vtype="B", lb=math.nan)
        with self.assertRaises(jkopt.InvalidProblemError):
            m.add_var(vtype="B", ub=math.nan)

        m.add_var(vtype="B")
        with self.assertRaises(jkopt.InvalidProblemError):
            m.optimize(method="bogus")

    def test_solver_problem_and_all_exports(self) -> None:
        problem = self._small_lp()
        solver = jkopt.Solver(problem)
        self.assertEqual(solver.problem.num_vars, 2)
        self.assertNotIn("QuadraticLayer", jkopt.__all__)

    def test_zero_copy_solution_arrays_are_cached_and_readonly(self) -> None:
        sol = jkopt.Solver(self._small_lp(), method="simplex").solve()
        x1, x2 = sol.x, sol.x
        y1, y2 = sol.y, sol.y
        self.assertIs(x1, x2)
        self.assertIs(y1, y2)
        self.assertFalse(x1.flags.writeable)
        self.assertFalse(y1.flags.writeable)
        with self.assertRaises(ValueError):
            x1[0] = 999.0

        m = jkopt.Model()
        x = m.add_var(vtype="B")
        milp = m.maximize(x)
        assert milp.incumbent is not None
        ix1, ix2 = milp.incumbent.x, milp.incumbent.x
        self.assertIs(ix1, ix2)
        self.assertFalse(ix1.flags.writeable)

    def test_warm_start_bound_updates_and_crossover(self) -> None:
        problem = self._small_lp()
        solver = jkopt.Solver(problem, jkopt.Settings(tolerance=1e-8), method="pdhg")
        solver.warm_start(np.array([3.0, 1.0]), np.array([-0.5, -0.5]))
        sol = solver.solve()
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        solver.crossover(jkopt.Settings(tolerance=1e-8))
        sol_c = solver.solve()
        self.assertEqual(sol_c.status, jkopt.Status.OPTIMAL)
        self.assertIsNotNone(solver.basis())

        solver.set_row_bounds(np.array([-math.inf, -math.inf]), np.array([2.0, 6.0]))
        sol2 = solver.solve()
        self.assertEqual(sol2.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol2.x, [0.0, 2.0], atol=1e-6)

        solver.set_var_bounds(np.array([0.0, 0.0]), np.array([2.0, 1.0]))
        sol3 = solver.solve()
        self.assertEqual(sol3.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol3.x, [1.0, 1.0], atol=1e-6)

    def test_concurrent_cancel_and_session_accessor(self) -> None:
        # Build a moderate LP so the PDHG solve stays active long enough for
        # another thread to contend on the solver mutex and cancel it.
        n = 400
        rng = np.random.default_rng(0)
        a = rng.standard_normal((n, n))
        c = -rng.uniform(0.1, 1.0, size=n)
        problem = jkopt.Problem(
            objective=c,
            constraints=a,
            row_lower=np.full(n, -math.inf),
            row_upper=np.full(n, 10.0),
            var_lower=np.zeros(n),
            var_upper=np.full(n, 10.0),
        )
        control = jkopt.Control()
        solver = jkopt.Solver(
            problem,
            jkopt.Settings(
                tolerance=1e-12,
                iteration_limit=100_000,
                check_every=16,
                control=control,
            ),
            method="pdhg",
        )
        results: dict[str, object] = {}

        def run_solve() -> None:
            results["solution"] = solver.solve()

        def probe_and_cancel() -> None:
            # Calling problem() while solve() holds the mutex must not starve cancel().
            results["num_vars"] = solver.problem.num_vars
            control.cancel()

        solve_thread = threading.Thread(target=run_solve)
        solve_thread.start()
        probe_thread = threading.Thread(target=probe_and_cancel)
        probe_thread.start()
        control.cancel()
        solve_thread.join(timeout=10.0)
        probe_thread.join(timeout=10.0)

        self.assertFalse(solve_thread.is_alive())
        self.assertFalse(probe_thread.is_alive())
        self.assertEqual(results["num_vars"], n)
        sol = results["solution"]
        self.assertIsInstance(sol, jkopt.Solution)
        assert isinstance(sol, jkopt.Solution)
        self.assertIn(sol.status, (jkopt.Status.INTERRUPTED, jkopt.Status.OPTIMAL))

    def test_sensitivity_nonzero_jvp_vjp_and_finite_diff(self) -> None:
        if not jkopt.has_direct():
            return
        # Strictly convex QP with inactive upper bound: unique, non-degenerate solution.
        # min 0.5*(2 x^2 + 4 y^2) - 2 x - 4 y  s.t.  x + y <= 10, x, y >= 0
        # Unconstrained optimum: x = 1, y = 1.
        a = np.array([[1.0, 1.0]])
        q = np.array([[2.0, 0.0], [0.0, 4.0]])
        c = np.array([-2.0, -4.0])
        problem = jkopt.Problem(
            objective=c,
            constraints=a,
            row_lower=[-math.inf],
            row_upper=[10.0],
            var_lower=[0.0, 0.0],
            var_upper=[math.inf, math.inf],
            quadratic=q,
        )
        sol, jvp, vjp = jkopt.solve_and_derivative(problem, jkopt.Settings(tolerance=1e-10))
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol.x, [1.0, 1.0], atol=1e-6)

        dc = np.array([0.3, -0.7])
        dp = jkopt.ProblemTangent(
            objective=dc,
            row_lower=np.zeros(1),
            row_upper=np.zeros(1),
            var_lower=np.zeros(2),
            var_upper=np.zeros(2),
            constraints=np.zeros(2),
            quadratic=np.zeros(2),
        )
        ds = jvp(dp)
        # Analytical: dx = -Q^{-1} dc = [-0.15, 0.175]
        np.testing.assert_allclose(ds.x, [-0.15, 0.175], atol=1e-6)

        # Adjoint identity: <JVP(dp), up> == <dp, VJP(up)>
        up = jkopt.SolutionTangent(x=np.array([1.2, -0.5]), y=np.array([0.0]), objective=0.0)
        grad = vjp(up)
        lhs = float(np.dot(ds.x, up.x) + np.dot(ds.y, up.y))
        rhs = float(np.dot(dp.objective, grad.objective))
        self.assertAlmostEqual(lhs, rhs, places=8)

        # Finite-difference check on objective perturbation
        eps = 1e-6
        p_plus = jkopt.Problem(
            objective=c + eps * dc,
            constraints=a,
            row_lower=[-math.inf],
            row_upper=[10.0],
            var_lower=[0.0, 0.0],
            var_upper=[math.inf, math.inf],
            quadratic=q,
        )
        s_plus = jkopt.Solver(p_plus, jkopt.Settings(tolerance=1e-12)).solve()
        fd_dx = (s_plus.x - sol.x) / eps
        np.testing.assert_allclose(ds.x, fd_dx, atol=1e-4)

        # Malformed tangent raises InvalidProblemError (not NonDifferentiableError)
        bad = jkopt.ProblemTangent(
            objective=np.zeros(5),
            row_lower=np.zeros(1),
            row_upper=np.zeros(1),
            var_lower=np.zeros(2),
            var_upper=np.zeros(2),
            constraints=np.zeros(2),
            quadratic=np.zeros(2),
        )
        with self.assertRaises(jkopt.InvalidProblemError):
            jvp(bad)

    def test_wgpu_solve_when_enabled(self) -> None:
        if not jkopt.has_wgpu():
            self.skipTest("built without wgpu feature")
        problem = self._small_lp()
        try:
            solver = jkopt.Solver(
                problem,
                jkopt.Settings(device="wgpu", precision="f32", tolerance=1e-4),
                method="pdhg",
            )
        except jkopt.InvalidProblemError as exc:
            self.skipTest(f"no wgpu adapter available in this environment: {exc}")
        sol = solver.solve()
        self.assertEqual(sol.status, jkopt.Status.OPTIMAL)
        np.testing.assert_allclose(sol.x, [3.0, 1.0], atol=1e-2)
        self.assertAlmostEqual(sol.objective, -5.0, places=2)


if __name__ == "__main__":
    unittest.main()
