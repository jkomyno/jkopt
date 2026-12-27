# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_grouped_costs import generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class GroupedCosts(KnownOptimum):
    def test_enumerated_sums_and_differences_match_highs(self):
        for suite in ("whole", "half", "lags", "half-lags"):
            for seed in range(7170, 7176):
                with self.subTest(suite=suite, seed=seed):
                    case = generate(seed, suite)
                    expected = optimum(case)
                    for order in ("original", "reverse", 453891):
                        self.assert_highs_optimum(mps(case, order), expected)


if __name__ == "__main__":
    unittest.main()
