# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_selections import SUITES, Resource, Selection, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Selections(KnownOptimum):
    def test_bounds_and_price_floor_survive_every_order(self):
        for seed in range(93841, 93847):
            for suite in SUITES:
                case = generate(seed, suite)
                for order in ["original", 84759]:
                    self.assert_highs_optimum(mps(case, order), optimum(case))

    def test_both_resource_and_budget_limits_change_the_optimum(self):
        r = Resource((-2, 6, 1, 2), 0, 3, -7)
        case = Selection(1, (2, 3, 5, 8), (r,), None)
        self.assertEqual(optimum(case), 5)
        self.assertEqual(optimum(case._replace(budget=(6, 8))), 8)
        with self.assertRaises(ValueError):
            optimum(case._replace(budget=(6, 7)))


if __name__ == "__main__":
    unittest.main()
