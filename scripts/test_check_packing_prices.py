# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_packing_prices import Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class PackingPrices(KnownOptimum):
    def test_best_two_items_meet_both_capacities(self):
        case = Case([-18, -60, -24, -24], [[9, 8, 10, 1], [3, 8, 3, 1]], [14, 7])
        self.assertEqual(optimum(case), -48)

    def test_expensive_unused_capacity_can_outweigh_tighter_fill(self):
        case = Case([0, 0], [[10, 9], [1, 6]], [10, 6], (7, 1))
        self.assertEqual(optimum(case), 5)
        self.assert_highs_optimum(mps(case), 5)

    def test_all_orders_match_highs(self):
        for suite in ("6", "8", "10", "slacks"):
            for seed in range(872019, 872043):
                case = generate(seed, suite)
                expected = optimum(case)
                self.assertEqual(mps(case), mps(case, "original"))
                for order in ("original", "reverse", 561794):
                    with self.subTest(suite=suite, seed=seed, order=order):
                        self.assert_highs_optimum(mps(case, order), expected)


if __name__ == "__main__":
    unittest.main()
