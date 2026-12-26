"""Independent controls for both exact product oracles."""

import unittest
from fractions import Fraction

from check_product_bounds import (
    Case,
    Switch,
    exhaustive,
    fixed,
    grouped,
    mps,
    overlapping,
    rescale,
    sorted_optimum,
)


class ProductTest(unittest.TestCase):
    def test_change_factor_units_and_loss_scale(self):
        item = Switch((4, 3, -1), [((6, -2, 1), (-4, 3, -2))])
        case = Case((3, 2), 1, (0, 4, -2), [item], [([1], 1)])
        scaled = rescale(case, (4, 0.125), 0.25)
        self.assertEqual(scaled.caps, (12, 0.25))
        self.assertEqual(scaled.cost, (0, 0.25, -4))
        self.assertEqual(scaled.switches[0].cost, (1, 0.1875, -2))
        self.assertEqual(
            scaled.switches[0].losses, [((1.5, -0.125, 2), (-1, 0.1875, -4))]
        )
        self.assertEqual(scaled.budgets, case.budgets)

    def test_loss_crossings_zero_and_box_boundaries(self):
        # The three losses coincide at u = v = 3/5.
        slopes = [(0, 3, 0), (0, 0, 3), (3, -1, -1)]
        self.assertEqual(fixed(slopes, (0, 0, 0), (2, 2), 1), Fraction(9, 5))
        self.assertEqual(fixed([(5, -2, 0)], (0, 1, 0), (8, 0), 1), Fraction(5, 2))
        self.assertEqual(fixed([(1, 0, 0)], (0, -2, -1), (2, 3), 1), -6)

    def test_grouped_vertex_bound_matches_exhaustive_masks(self):
        for seed in range(32):
            with self.subTest(seed=seed):
                model = grouped(seed, 3 + seed % 4)
                self.assertEqual(exhaustive(model), sorted_optimum(model))

    def test_minimum_count_allows_extra_profitable_switches(self):
        items = [Switch((v, 0, 0), [((0, 0, 0), (1, 0, 0))]) for v in [-7, -9, -8, -10]]
        model = Case((5, 4), 2, (0, 0, 0), items, [([-1] * 4, -2), ([1, 1, 0, 0], 1)])
        self.assertEqual(exhaustive(model), -25)
        self.assertEqual(sorted_optimum(model), -25)

    def test_reject_unsupported_cost_loss_or_budget(self):
        model = grouped(1, 5)
        altered = Switch((1, 1, 1), [((1, 0, 0), (1, 1, 0))])
        for bad in [
            model._replace(cost=(0, 0, -1)),
            model._replace(switches=[altered, *model.switches[1:]]),
            model._replace(budgets=[([1] * 5, 1), model.budgets[1]]),
        ]:
            with self.assertRaises(ValueError):
                sorted_optimum(bad)

    def test_orders_change_only_the_traversal(self):
        model = grouped(310, 16)
        original = mps(model).splitlines()
        for order in ["reverse", 3151]:
            other = mps(model, order).splitlines()
            self.assertNotEqual(original, other)
            self.assertCountEqual(original, other)

    def test_intersecting_quotas_have_witnesses_in_both_directions(self):
        signs = set()
        for seed in range(8):
            problem = overlapping(seed, 5, seed // 4 + 1)
            (left, _), (right, _) = problem.budgets
            signs.add((min(left) < 0, min(right) < 0))
            groups = {(abs(a), abs(b)) for a, b in zip(left, right, strict=True)}
            self.assertEqual(groups, {(0, 0), (0, 1), (1, 0), (1, 1)})
            self.assertIsInstance(exhaustive(problem), Fraction)
        self.assertEqual(len(signs), 4)


if __name__ == "__main__":
    unittest.main()
