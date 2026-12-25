"""Exercise both teams, the shared shooting driver and native flight helpers."""

import unittest

import numpy as np
from jkopt import Control, InvalidProblemError, SolverError, flight, game, trajectory


class Cart(trajectory.Model):
    def dynamics(self, k, x, u):
        return [x[0] + x[1] + u[0] / 2, x[1] + u[0]]

    def stage(self, k, x, u, next_state, terms):
        terms.cost(0.5 * u[0].square())
        terms.bound(f"speed {k}", next_state[1], -2, 2)
        self.old = terms

    def terminal(self, x, terms):
        terms.cost((1 - x[0]).square() / 2)


class TestGames(unittest.TestCase):
    def test_strategies(self):
        lanes = game.routes([[0, 1], [0, 2], [1, 1], [2, 2]], 0, [], 2)
        exits = game.routes([[3, 1], [3, 2], [1, 4], [2, 4]], 3, [4], 2)
        for n, m, value in [(1, 1, 0.5), (1, 3, 1.5), (3, 1, 1), (2, 3, 3)]:
            board = game.Game([lanes] * n, [exits] * m, [4], game.Scoring.DISTINCT)
            result = board.solve()
            self.assertAlmostEqual(result.lower, value)
            self.assertAlmostEqual(result.upper, value)
            self.assertEqual(result.payoff.shape, (2**n, 2**m))
            p, q = result.taggers, result.runners
            self.assertAlmostEqual(sum(p.probabilities), 1)
            self.assertAlmostEqual(sum(q.probabilities), 1)
            self.assertAlmostEqual(
                min(np.asarray(p.probabilities) @ result.payoff), value
            )
            self.assertAlmostEqual(
                max(result.payoff @ np.asarray(q.probabilities)), value
            )
            for i, a in enumerate(p.choices):
                for j, b in enumerate(q.choices):
                    outcome = board.score(a, b)
                    self.assertEqual(outcome.escaped_at, [2] * m)
                    self.assertEqual(sum(outcome.damage), result.payoff[i, j])
            self.assertEqual(len(p.sample(0.7)), n)
            self.assertEqual(len(q.sample(0.2)), m)

    def test_menu_snapshot_and_custom_policy(self):
        lanes = [[[0, 1], [0, 2]]]
        board = game.Game(lanes, [[[1, 0]]], [0])
        lanes[0].clear()
        self.assertEqual(board.taggers[0][1], [0, 2])
        self.assertEqual(board.runners, [[[1, 0]]])
        self.assertEqual(board.safe, [0])
        self.assertEqual(board.scoring, game.Scoring.REPEATED)
        p = game.Policy([[0], [1]], [0.25, 0.75])
        self.assertEqual(p.sample(0.25), [1])
        with self.assertRaises(ValueError):
            game.Policy([[0]], [0.9])

    def test_failures(self):
        board = game.Game([[[0, 1]]], [[[1, 0]]])
        self.assertEqual(board.score([0], [0]).damage, [1])
        stop = Control()
        stop.cancel()
        with self.assertRaisesRegex(SolverError, "Interrupted"):
            board.solve(control=stop)
        with self.assertRaises(InvalidProblemError):
            board.score([1], [0])
        with self.assertRaises(InvalidProblemError):
            game.Game([[[0, 1]]], [[[1, 0]]], [2]).solve()

    def test_dynamics(self):
        model = flight.Model(dt=0.5, drag=0.25)
        initial = flight.State(1, 2, 2, 0)
        end = model.advance(initial, flight.Input(2, 1))
        self.assertEqual(end.speed, 2.5)
        np.testing.assert_allclose(model.estimate(initial, end.position), end)
        controller = flight.Controller(**model._asdict(), links=[flight.Link(0, 1, 4)])
        plan = controller.step(
            [flight.State(), flight.State(0, 2)],
            [flight.Scenario([[[1, 0], [1, 2]]])],
            [flight.Disc(8, 8, 1)],
        )
        np.testing.assert_equal(plan.steps[0].inputs, plan.inputs[0])

    def test_callbacks_and_derivatives(self):
        x = trajectory.Dual(2, 1)
        self.assertAlmostEqual((2 / x).tangent, -0.5)
        self.assertAlmostEqual(x.sin_cos()[0].tangent, np.cos(2))
        for mode in trajectory.Method:
            for segment in (None, 1):
                model = Cart()
                result = trajectory.Trajectory(
                    model, [0, 0], [-1], [1], segment=segment
                ).solve([0, 0], mode)
                self.assertEqual(result.report.status, "Converged")
                np.testing.assert_allclose(result.controls, [3 / 7, 1 / 7], atol=2e-6)
                np.testing.assert_allclose(
                    result.shifted_controls(), [1 / 7, 1 / 7], atol=2e-6
                )
                with self.assertRaisesRegex(RuntimeError, "expired"):
                    model.old.cost(x)
        limited = trajectory.Trajectory(Cart(), [0, 0], [-1], [1]).solve(
            [1, 1, 1], iteration_limit=0
        )
        self.assertEqual(limited.report.worst_row.name, "speed 2")

    def test_capture_uses_squared_margin_and_expires_after_the_callback(self):
        class Intercept(trajectory.Model):
            def dynamics(self, k, x, u):
                return [x[0] + u[0]]

            def terminal(self, x, terms):
                terms.cost(x[0].square())
                terms.capture("goal", (x[0] - 1, 0.0), 0.5, margin=0.09)
                self.saved = terms

        model = Intercept()
        problem = trajectory.Trajectory(model, [0], [0], [2])
        result = problem.solve([0])
        self.assertEqual(result.report.status, "Converged")
        self.assertAlmostEqual(result.controls[0], 0.6, places=5)
        limited = problem.solve([0], iteration_limit=0)
        row = limited.report.worst_row
        self.assertEqual((row.name, row.stage), ("goal", 1))
        self.assertAlmostEqual(row.amount, 0.84)
        with self.assertRaisesRegex(RuntimeError, "expired"):
            model.saved.capture("late", [0.0], 1)
        with self.assertRaisesRegex(RuntimeError, "expired"):
            model.saved.miss_distance("late", [0.0], 1)
        with self.assertRaisesRegex(RuntimeError, "expired"):
            model.saved.miss_distance_chord("late", [0.0], [1.0], 1)

    def test_chord_finds_a_crossing_between_clear_samples(self):
        class Passage(trajectory.Model):
            def dynamics(self, k, x, u):
                return [x[0] + u[0]]

            def stage(self, k, x, u, end, terms):
                terms.miss_distance_chord("crossing", x, end, 0.5)

            def terminal(self, x, terms):
                terms.miss_distance("endpoint", x, 0.75)

        problem = trajectory.Trajectory(Passage(), [-1], [0], [2])
        for seed, name, stage, amount in [
            (2, "crossing", 0, 1.25),
            (1, "endpoint", 1, 0.5625),
        ]:
            result = problem.solve([seed], iteration_limit=0)
            self.assertEqual(result.report.status, "IterationLimit")
            row = result.report.worst_row
            self.assertEqual((row.name, row.stage), (name, stage))
            self.assertAlmostEqual(row.amount, amount)

    def test_invalid_distance_geometry_rejects_the_solve(self):
        class Invalid(Cart):
            def terminal(self, x, terms):
                self.emit(terms, x)

        model = Invalid()
        problem = trajectory.Trajectory(model, [0, 0], [-1], [1])
        for emit in (
            lambda t, x: t.capture("empty", [], 1),
            lambda t, x: t.miss_distance("radius", x, -1),
            lambda t, x: t.capture("margin", x, 1, margin=np.nan),
            lambda t, x: t.miss_distance_chord("shape", x, x[:1], 1),
        ):
            model.emit = emit
            with self.assertRaises(ValueError):
                problem.solve([0])

    def test_scenarios_and_callback_failure(self):
        class Pair(trajectory.Model):
            def dynamics(self, k, x, u):
                return [x[0] + u[0]]

            def terminal(self, x, terms):
                terms.loss(0, x[0].square())
                terms.loss(1, (x[0] - 2).square())

        result = trajectory.Trajectory(Pair(), [0], [0], [2], scenarios=2).solve([0])
        self.assertEqual(result.report.active_scenarios, (0, 1))
        self.assertAlmostEqual(result.controls[0], 1, places=5)
        with self.assertRaises(NotImplementedError):
            trajectory.Trajectory(trajectory.Model(), [0], [0], [2]).solve([0])
