"""Exercise both teams in simultaneous escape games."""

import unittest

import numpy as np
from jkopt import Control, InvalidProblemError, SolverError, game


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
