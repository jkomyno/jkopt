"""Exercise the stateful controller through the installed extension."""

import unittest

import numpy as np
from jkopt import Control, InvalidProblemError, SolverError
from jkopt.flight import Controller


class TestFlight(unittest.TestCase):
    def test_minimax(self):
        for method in ("sqp", "scp"):
            controller = Controller(method=method)
            paths = np.array([[[[0, 0]]], [[[2, 0]]]])
            plan = controller.step(np.zeros((1, 4)), paths)
            np.testing.assert_allclose(plan.inputs, [[[1, 0]]], atol=1e-6)
            np.testing.assert_allclose(plan.states, [[[1, 0, 1, 0]]], atol=1e-6)
            self.assertAlmostEqual(plan.cost, 1.1, places=5)
            self.assertEqual(controller.last_report().active_scenarios, (0, 1))

    def test_roles_and_cache(self):
        controller = Controller(links=[(0, 1, 4)], segment=1)
        states = np.array([[0, -1, 0, 0], [0, 1, 0, 0]])
        paths = [[[[1, 1], [1, -1]], [[2, 1], [2, -1]]]]
        plan = controller.step(states, paths)
        np.testing.assert_array_equal(plan.roles, [1, 0])
        self.assertFalse(plan.warm_started)
        np.testing.assert_array_equal(
            controller.warm_start(), plan.inputs[[1, 1]].ravel()
        )
        self.assertTrue(controller.step(states, paths).warm_started)
        with self.assertRaises(InvalidProblemError):
            controller.step(states[:, :2], paths)
        self.assertIsNone(controller.warm_start())
        self.assertFalse(controller.step(states, paths).warm_started)
        controller.reset()
        self.assertIsNone(controller.last_report())
        self.assertFalse(controller.step(states, paths).warm_started)

    def test_stops_and_diagnostics(self):
        controller = Controller()
        states, paths = [[0, 0, 0, 0]], [[[[1, 0]]]]
        with self.assertRaisesRegex(SolverError, "IterationLimit"):
            controller.step(states, paths, iteration_limit=0)
        self.assertEqual(controller.last_report().status, "IterationLimit")
        controller.step(states, paths)
        with self.assertRaisesRegex(SolverError, "TimeLimit"):
            controller.step(states, paths, time_limit=0)
        self.assertIsNone(controller.last_report())
        self.assertFalse(controller.step(states, paths).warm_started)
        cancel = Control()
        cancel.cancel()
        with self.assertRaisesRegex(SolverError, "Interrupted"):
            controller.step(states, paths, control=cancel)
        with self.assertRaises(SolverError):
            controller.step(states, paths, [[0, 0, 1]])
        with self.assertRaises(InvalidProblemError):
            Controller(segment=0)
