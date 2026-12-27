# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_transport import Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Transport(KnownOptimum):
    def test_fixed_cost_charged_once_and_forbidden_lane_respected(self):
        prices = {(i, j): (1 if i == j else 5, 2) for i in range(2) for j in range(2)}
        case = Case((3, 3), (3, 3), prices, False)
        self.assertEqual(optimum(case), 14)
        self.assertEqual(optimum(case._replace(blocked=True)), 22)
        with self.assertRaises(ValueError):
            optimum(case._replace(supply=(2, 3)))

    def test_enumeration_matches_highs_in_each_order(self):
        for suite in ("setup", "freight", "blocked", "loose"):
            for seed in (1764, 1769):
                case = generate(seed, suite)
                expected = optimum(case)
                if suite == "loose":
                    self.assertEqual(expected, optimum(generate(seed, "setup")))
                    self.assertNotIn(" UP bnd ", mps(case))
                original = mps(case)
                for order in ("original", "reverse", 73181):
                    text = mps(case, order)
                    self.assertEqual(sorted(original.splitlines()), sorted(text.splitlines()))
                    self.assert_highs_optimum(text, expected)


if __name__ == "__main__":
    unittest.main()
