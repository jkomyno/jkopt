"""Run the release tests with only the staged Blood extension."""
import re
import sys
import unittest
from pathlib import Path

import numpy as np

import jkopt
from jkopt import _native


class BindingTests(unittest.TestCase):
    def test_implied_upper_bound_is_rechecked_for_each_ray(self):
        def model(limit):
            return _native.Problem(
                "min", [0] * 3, [0, 1, 4, 7], [0, 0, 1, 2, 0, 1, 2],
                [1, np.nextafter(1., 2.), 1, 1, 1, 1, 1], [-np.inf, 1, -np.inf],
                [limit, np.inf, 0], [-np.inf] * 3, [np.inf] * 3,
            )

        proof = _native.Certificate("infeasible", y=np.array([0., 1., -1.]))
        self.assertTrue(proof.verify(model(10)))
        self.assertFalse(proof.verify(model(np.inf)))

    def test_rational_unbounded_anchor(self):
        def model(rhs):
            return _native.Problem("min", [0, -1], [0, 1], [0], [3], [rhs], [rhs], [0, 0], [1, np.inf])

        cert = _native.Solver(model(1), method="hsd").solve().certificate
        self.assertEqual(cert.kind, "unbounded")
        self.assertEqual(cert.feasible[0], 1 / 3)
        self.assertTrue(cert.verify(model(1)))
        self.assertFalse(cert.verify(model(2)))

    def test_wide_anchor_keeps_the_odd_denominator(self):
        model = _native.Problem(
            "min", [0, 0, -1], [0, 1, 2], [0, 1], [100000007, 100000037],
            [1, 1], [1, 1], [0, 0, 0], [1, 1, np.inf],
        )
        cert = _native.Solver(model, method="simplex").solve().certificate
        self.assertEqual(cert.denominator, 10000004400000259)
        self.assertTrue(cert.verify(model))
        cert.numerators[0] += 1
        self.assertFalse(cert.verify(model))

    def test_strict_mps_reports_the_section_even_for_zero_curvature(self):
        text = "ROWS\n N c\nCOLUMNS\n x c 1\nQUADOBJ\n x x 0\nENDATA\n"
        with self.assertRaisesRegex(ValueError, "line 5 .*UnsupportedSection.*QUADOBJ"):
            _native.parse_mps(text)
        self.assertEqual(_native.parse_qps(text).column_names, ["x"])

    def test_layer_preserves_warm_batch_across_backward_and_invalid_data(self):
        layer = _native.Layer([0, 2], [0, 1], [1, 1], [1, 1], [0], 1e-10)
        first, saved = layer.forward([-2, 0], [1])
        self.assertGreater(layer._iterations, 0)
        first[0] = 4
        layer.backward(saved, [1, 0])
        with self.assertRaises(ValueError):
            layer.forward([1], [1])
        second, _ = layer.forward([-2, 0], [1])
        self.assertEqual(layer._iterations, 0)
        np.testing.assert_array_equal(second, [1.5, -0.5])
        layer.reset()
        layer.forward([-2, 0], [1])
        self.assertGreater(layer._iterations, 0)

    def test_direct_and_auto_warm_maximization_after_update(self):
        p = _native.Problem(
            "maximize", [4], [0, 1], [0], [1], [-np.inf], [1], [-np.inf], [np.inf],
            q_row_ptr=[0, 1], q_col_idx=[0], q_values=[-2],
        )
        for method in ("direct", "auto"):
            solver = _native.Solver(p, method=method, tolerance=1e-8)
            self.assertAlmostEqual(solver.solve().y[0], 2.0, places=6)
            self.assertEqual(solver._cache.factorizations, 1)
            self.assertEqual(solver.solve().iterations, 0)
            solver.set_objective([3])
            solver.set_row_bounds([-np.inf], [2])
            self.assertAlmostEqual(solver.solve().x[0], 1.5, places=6)
            self.assertEqual(solver.solve().iterations, 0)
            self.assertEqual(solver._cache.factorizations, 1)
            solver.set_row_bounds([1], [1])
            self.assertAlmostEqual(solver.solve().x[0], 1, places=6)
            self.assertEqual(solver._cache.factorizations, 2)
            solver.set_row_bounds([1.2], [1.2])
            self.assertAlmostEqual(solver.solve().x[0], 1.2, places=6)
            self.assertEqual(solver._cache.factorizations, 2)

    def test_session_validation_before_solving(self):
        p = _native.Problem("min", [2], [0, 1], [0], [1], [1], [2], [0], [4])
        for options in (
            dict(method="qp"), dict(method="socp"), dict(method="direct", threads=2),
            dict(method="simplex", precision="f32"), dict(check_every=2**32),
        ):
            with self.assertRaises(ValueError):
                _native.Solver(p, **options)
        with self.assertRaises(ValueError):
            _native.Problem("min", [2], [0, 2], [0, 0], [1, 2], [1], [2], [0], [4])
        with self.assertRaises(ValueError):
            _native.solve_milp(p, [0], tolerance=1)

    def test_hessian_validation_at_construction(self):
        for sense, value, column in (("min", -1, 0), ("max", 1, 0), ("min", 2, 1)):
            with self.assertRaisesRegex(ValueError, "Hessian"):
                _native.Problem(
                    sense, [0, 0], [0], [], [], [], [], [0, 0], [1, 1],
                    q_row_ptr=[0, 1, 1], q_col_idx=[column], q_values=[value],
                )

    def test_milp_threads_and_repeated_integer_columns(self):
        p = jkopt.Problem(
            [-1, -2], [[1, 1], [1, 3]], [-np.inf, -np.inf], [4, 6]
        )
        result = jkopt.solve_milp(
            p, [1, 0, 1], settings=jkopt.Settings(threads=2)
        )
        self.assertEqual(result.status, jkopt.MilpStatus.OPTIMAL)
        np.testing.assert_array_equal(result.incumbent.x, [3, 1])

    def test_basis_before_iteration_and_after_crossover(self):
        p = _native.Problem("min", [2], [0, 1], [0], [1], [1], [2], [0], [4])
        simplex = _native.Solver(p, method="simplex")
        self.assertEqual(simplex.basis(), (["lower"], ["basic"]))
        simplex.warm_start([3], [0])
        self.assertEqual(simplex.basis(), (["upper"], ["basic"]))
        solver = _native.Solver(p, method="pdhg")
        solver.warm_start([1], [2])
        self.assertEqual(solver.crossover(iteration_limit=0), 0)
        self.assertEqual(solver.basis(), (["basic"], ["lower"]))
        self.assertEqual(solver.crossover(), 0)
        self.assertEqual(solver.solve().status, "optimal")

    def test_reuse_simplex_factor_and_resume_iteration_limit(self):
        p = _native.Problem(
            "min", [-1, -2], [0, 2, 4], [0, 1, 0, 1], [1, 1, 1, 3],
            [-np.inf, -np.inf], [4, 6], [0, 0], [np.inf, np.inf],
        )
        for method in ("simplex", "auto"):
            solver = _native.Solver(p, method=method, iteration_limit=1)
            self.assertEqual(solver.solve().status, "iteration_limit")
            solved = solver.solve()
            self.assertEqual(solved.status, "optimal")
            np.testing.assert_allclose(solved.x, [3, 1])
            self.assertEqual(solver._cache.reuses, 1)
            solver.set_row_bounds([-np.inf, -np.inf], [4, 9])
            solver.set_objective([-2, -3])
            edited = solver.solve()
            self.assertEqual(edited.iterations, 0)
            np.testing.assert_allclose(edited.x, [1.5, 2.5])
            self.assertEqual(solver._cache.reuses, 2)

    def test_unit_box_crossover_counts_pushes_and_respects_budget(self):
        n = 300
        p = jkopt.Problem(
            np.zeros(n), np.ones((1, n)), [150], [150], np.zeros(n), np.ones(n)
        )
        for limit, pushes in ((n - 1, 0), (n, n)):
            solver = jkopt.Solver(p, method="pdhg")
            solver.warm_start(np.full(n, 0.5), [0])
            self.assertEqual(solver.crossover(jkopt.Settings(iteration_limit=limit)), pushes)
            cols, rows = solver.basis()
            self.assertEqual((cols + rows).count("basic"), 1)
            result = solver.solve()
            self.assertEqual(result.status, jkopt.Status.OPTIMAL)
            self.assertAlmostEqual(result.x.sum(), 150)
            if pushes:
                self.assertEqual(result.iterations, 0)

    def test_small_crossover_push_to_blocking_bound(self):
        p = jkopt.Problem([-2, -1], [[1, 1]], [1], [1], [0, 0], [1, 1])
        solver = jkopt.Solver(p, method="pdhg")
        solver.warm_start([0.5, 0.5], [0])
        self.assertEqual(solver.crossover(), 0)
        self.assertEqual(solver.basis(), (["upper", "lower"], ["basic"]))
        result = solver.solve()
        self.assertEqual(result.status, jkopt.Status.OPTIMAL)
        np.testing.assert_array_equal(result.x, [1, 0])

    def test_large_crossover_preserves_rebuilt_sparse_factor(self):
        n = 300
        a = np.eye(n) * 2 + np.eye(n, k=-1) * 0.25 + np.eye(n, k=1) * 0.25
        row, col = np.nonzero(a)
        ptr = np.r_[0, np.cumsum(np.bincount(row))]
        rhs = a @ np.full(n, 0.5)
        p = _native.Problem(
            "min", np.zeros(n), ptr, col, a[row, col], rhs, rhs, np.zeros(n), np.ones(n)
        )
        solver = _native.Solver(p, method="pdhg")
        solver.warm_start(np.full(n, 0.5), np.zeros(n))
        self.assertEqual(solver.crossover(), n)
        np.testing.assert_allclose(solver.solve().x, 0.5)
        solver.set_row_bounds(rhs / 2, rhs / 2)
        result = solver.solve()
        self.assertEqual(result.status, "optimal")
        self.assertEqual(result.iterations, 0)
        self.assertEqual(solver._cache.reuses, 1)
        np.testing.assert_allclose(result.x, 0.25)

    def test_isolated_solver_data(self):
        p = jkopt.Problem([-1.0], [[1.0]], [-np.inf], [2.0])
        solver = jkopt.Solver(p)
        cost = p.objective
        with self.assertRaises(ValueError):
            cost.flags.writeable = True
        cost.dtype = np.uint8
        self.assertEqual(p.objective.dtype, np.float64)
        self.assertAlmostEqual(solver.solve().x[0], 2.0)
        self.assertEqual(solver.problem.objective.shape, (1,))

    def test_generated_abi_rejects_wrong_element_type(self):
        with self.assertRaisesRegex(ValueError, "uint8"):
            _native._abi.jkopt_parse(np.array([0.0]), np.empty(0, np.uint8))

    def test_warm_worker_cancel(self):
        p = jkopt.Problem([-1.0], [[1.0]], [-np.inf], [2.0])
        control = jkopt.Control()
        solver = jkopt.Solver(
            p, jkopt.Settings(threads=2, control=control), method="pdhg"
        )
        self.assertEqual(solver.solve().status, jkopt.Status.OPTIMAL)
        control.cancel()
        self.assertEqual(solver.solve().status, jkopt.Status.INTERRUPTED)
        control.reset()
        self.assertEqual(solver.solve().status, jkopt.Status.OPTIMAL)



root = Path(__file__).resolve().parents[2]
pkg = root / ".cache/blood-port/dist/python/jkopt"
if Path(_native.__file__).resolve() != pkg / "_native.py":
    raise RuntimeError(f"Unexpected extension from {_native.__file__}")
header = (root / "capi/include/jkopt.h").read_text()
symbols = set(re.findall(r"\b(jkopt_\w+)\(", header))
missing = [name for name in sorted(symbols) if not hasattr(_native._lib, name)]
if missing or not symbols:
    raise RuntimeError(f"Missing C symbols {missing}")
print(f"Loaded {len(symbols)} C API symbols from {_native._lib._name}", flush=True)
tests = unittest.defaultTestLoader.discover(str(root / "python/tests"))
tests.addTests(unittest.defaultTestLoader.loadTestsFromTestCase(BindingTests))
sys.exit(not unittest.TextTestRunner(verbosity=2).run(tests).wasSuccessful())
