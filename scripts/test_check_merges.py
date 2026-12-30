# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_merges import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Merges(KnownOptimum):
    def test_interleavings_match_direct_model_in_either_order(self):
        for seed in range(35351, 35357):
            for unit in SUITES:
                case = generate(seed, unit)
                price = optimum(case)
                self.assertEqual(optimum(case[::-1]), price)
                self.assert_highs_optimum(mps(case, "original"), price)
                self.assert_highs_optimum(mps(case, 614971), price)


if __name__ == "__main__":
    unittest.main()
