"""Tests for the optional CVXPY conic solver backend (jkopt[cvxpy])."""

from __future__ import annotations

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("cvxpy") is not None, "requires cvxpy")
class TestCvxpyBackend(unittest.TestCase):
    def test_lp(self) -> None:
        import cvxpy as cp
        from jkopt.cvxpy import JKOPT

        x = cp.Variable(2, nonneg=True)
        constraints = [x[0] + x[1] <= 4, x[0] + 3 * x[1] <= 6]
        prob = cp.Problem(cp.Minimize(-x[0] - 2 * x[1]), constraints)
        prob.solve(solver=JKOPT(), eps=1e-8)
        self.assertEqual(prob.status, cp.OPTIMAL)
        np.testing.assert_allclose(x.value, [3.0, 1.0], atol=1e-5)
        self.assertAlmostEqual(prob.value, -5.0, places=5)
        self.assertIsNotNone(constraints[0].dual_value)

    def test_lp_equality_and_infeasible(self) -> None:
        import cvxpy as cp
        from jkopt.cvxpy import JKOPT

        x = cp.Variable(2)
        prob = cp.Problem(cp.Minimize(x[0] + 2 * x[1]), [x[0] + x[1] == 1, x >= 0])
        prob.solve(solver=JKOPT(), eps=1e-8)
        self.assertEqual(prob.status, cp.OPTIMAL)
        np.testing.assert_allclose(x.value, [1.0, 0.0], atol=1e-5)

        inf_prob = cp.Problem(cp.Minimize(x[0]), [x[0] <= 1, x[0] >= 2])
        inf_prob.solve(solver=JKOPT(), jkopt_method="simplex")
        self.assertEqual(inf_prob.status, cp.INFEASIBLE)

    def test_socp_and_qp(self) -> None:
        import cvxpy as cp
        from jkopt.cvxpy import JKOPT

        x = cp.Variable(2)
        prob = cp.Problem(cp.Maximize(x[0] + x[1]), [cp.norm2(x) <= 1.0])
        prob.solve(solver=JKOPT(), eps=1e-6)
        self.assertEqual(prob.status, cp.OPTIMAL)
        np.testing.assert_allclose(x.value, [1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0)], atol=1e-3)

        # QP canonicalized by CVXPY to SOCP
        y = cp.Variable(2, nonneg=True)
        qp = cp.Problem(cp.Minimize(cp.sum_squares(y - np.array([1.0, 2.0]))), [cp.sum(y) <= 1.0])
        qp.solve(solver=JKOPT(), eps=1e-6)
        self.assertEqual(qp.status, cp.OPTIMAL)
        np.testing.assert_allclose(y.value, [0.0, 1.0], atol=1e-3)


if __name__ == "__main__":
    unittest.main()
