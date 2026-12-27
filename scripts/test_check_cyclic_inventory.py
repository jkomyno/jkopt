# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_cyclic_inventory import Case, Period, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class CyclicInventory(KnownOptimum):
    def test_share_one_fee_and_carry_across_the_last_period(self):
        periods = [Period(1, 2, 6, 3, 0, 0), Period(1, 2, 2, 3, 0, 0)]
        case = Case([periods, periods], [7], "direct")
        self.assertEqual(optimum(case), 7 + 2 * (3 + 2))
        self.assert_highs_optimum(mps(case), optimum(case))

    def test_independent_stock_enumeration_matches_highs(self):
        for seed in range(938, 942):
            for suite in ("direct", "billed", "limited"):
                case = generate(seed, suite)
                expected = optimum(case)
                if suite == "billed":
                    self.assertEqual(expected, optimum(generate(seed, "direct")))
                for order in ("original", "reverse", 82435):
                    self.assert_highs_optimum(mps(case, order), expected)


if __name__ == "__main__":
    unittest.main()
