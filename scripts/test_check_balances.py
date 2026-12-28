# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_balances import generate, mps, optimum
from compare_known_milp import highs_objective


class BalanceChecks(unittest.TestCase):
    def test_signed_prices_and_row_pairs_match_milp(self):
        positive = 0
        for seed in range(90, 103):
            case = generate(seed, "small")
            value = optimum(case)
            positive += int(value > 0)
            for order in (None, "reverse", 174387):
                self.assertAlmostEqual(highs_objective(mps(case, order)), value)
        self.assertGreater(positive, 0)

    def test_planted_optimum_is_independent_of_order(self):
        for suite in ("split", "priced", "wide"):
            for seed in range(6):
                case = generate(seed, suite)
                self.assertEqual(optimum(case), 0)
                reverse = mps(case, "reverse")
                self.assertNotEqual(reverse, mps(case))
                self.assertEqual(reverse, mps(generate(seed, suite), "reverse"))
                case.totals[0] += 1
                with self.assertRaises(ValueError):
                    optimum(case)


if __name__ == "__main__":
    unittest.main()
