import unittest

from check_full_cases import SUITES, Line, Orders, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Cases(KnownOptimum):
    def test_partial_case_can_change_which_order_is_admitted(self):
        items = ((0, 1), (1, 1))
        for stock, best in ((0, -4), (1, -6)):
            model = Orders((-6, 2), (Line(items, 2, stock),))
            self.assertEqual(optimum(model), best)
            self.assert_highs_optimum(mps(model), best)

    def test_full_case_counts_agree_with_subset_minima(self):
        for suite in SUITES:
            for seed in range(981665, 981670):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, seed), optimum(model))


if __name__ == "__main__":
    unittest.main()
