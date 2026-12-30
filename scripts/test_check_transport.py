# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_transport import EXTENDED, SUITES, Case, generate, mps, optimum, scaled
from test_compare_known_milp import KnownOptimum


class Transport(KnownOptimum):
    def test_fixed_cost_charged_once_and_forbidden_lane_respected(self):
        prices = {(i, j): (1 if i == j else 5, 2) for i in range(2) for j in range(2)}
        case = Case((3, 3), (3, 3), prices, False)
        self.assertEqual(optimum(case), 14)
        self.assertEqual(optimum(case._replace(blocked=True)), 22)
        with self.assertRaises(ValueError):
            optimum(case._replace(supply=(2, 3)))

    def test_signed_sparse_and_capacitated_designs(self):
        for suite in EXTENDED:
            for seed in range(568821, 568825):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))
        regular = generate(528731, "setup")
        prices = dict(regular.prices)
        del prices[0, 0]
        self.assertEqual(
            optimum(regular._replace(prices=prices)),
            optimum(regular._replace(blocked=True)),
        )

    def test_unit_changes_retain_the_integral_oracle(self):
        for suite in (*SUITES, *EXTENDED):
            for seed in range(71432, 71436):
                original = generate(seed, suite)
                case = scaled(original, seed)
                self.assertEqual(
                    optimum(case), optimum(original) * case.flow_unit * case.price_unit
                )
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_enumeration_matches_highs_in_each_order(self):
        for suite in SUITES:
            for seed in (1764, 1769):
                case = generate(seed, suite)
                expected = optimum(case)
                if suite == "loose":
                    self.assertEqual(expected, optimum(generate(seed, "setup")))
                    self.assertNotIn(" UP bnd ", mps(case))
                original = mps(case)
                for order in ("original", "reverse", 73181):
                    text = mps(case, order)
                    self.assertEqual(
                        sorted(original.splitlines()), sorted(text.splitlines())
                    )
                    self.assert_highs_optimum(text, expected)


if __name__ == "__main__":
    unittest.main()
