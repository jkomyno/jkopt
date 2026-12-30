# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_product_bounds import exhaustive
from check_weighted_products import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class WeightedProducts(KnownOptimum):
    def test_vertex_prices_agree_with_fixed_binary_assignments(self):
        for suite in SUITES:
            for seed in range(33050, 33056):
                model = generate(seed, suite, 4 + seed % 2)
                self.assertEqual(optimum(model), exhaustive(model))

    def test_reference_solves_the_written_model(self):
        for suite in SUITES:
            for seed in range(147063, 147069):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model), float(optimum(model)))

    def test_both_budgets_are_enforced(self):
        model = generate(14083, "trade")
        for i in range(2):
            budgets = model.budgets.copy()
            budgets[i] = ([0] * len(model.switches), -1)
            with self.assertRaises(ValueError):
                optimum(model._replace(budgets=budgets))


if __name__ == "__main__":
    unittest.main()
