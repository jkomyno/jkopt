import unittest
from itertools import product

from check_load_moves import SUITES, Moves, dot, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class MovesTest(KnownOptimum):
    def test_price_fixing_agrees_with_full_enumeration(self):
        for suite in ("pairs", "coupled", "compound"):
            for seed in range(681461, 681465):
                model = generate(seed, suite)
                x = next(
                    x for x in product((0, 1), repeat=len(model.costs))
                    if all(dot(row, x) <= b for row, b in zip(model.loads, model.limits))
                )
                for price in (0, 1, 7):
                    priced = model._replace(prices=(price,) * len(model.loads), point=x)
                    self.assertEqual(optimum(model), optimum(priced))

    def test_bad_price_or_infeasible_point_cannot_set_the_target(self):
        model = Moves(((-4, 2), (1, -3)), (-1, 3), (6, -5))
        self.assertEqual(optimum(model), 1)
        for prices, point in (((-1, 0), (1, 1)), ((0, 2), (0, 0)), ((2, 0), (2, 0))):
            with self.assertRaises(ValueError):
                optimum(model._replace(prices=prices, point=point))

    def test_weights_on_both_alternatives_and_multiple_rows(self):
        for suite in ("compound", "overlap"):
            rows = generate(687487, suite).loads
            counts = {
                (sum(v < 0 for v in column), sum(v > 0 for v in column))
                for column in zip(*rows)
            }
            self.assertIn((2, 2), counts)
            self.assertIn((2, 1), counts)
            self.assertIn((1, 2), counts)

    def test_signed_changes_match_an_independent_solver(self):
        for suite in SUITES:
            for seed in range(681461, 681466):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, seed), optimum(model))


if __name__ == "__main__":
    unittest.main()
