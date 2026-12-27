# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_backlogs import Period, Supplier, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Backlogs(KnownOptimum):
    def test_wait_for_one_delivery_or_pay_two_fees(self):
        supplier = Supplier(4, 10, (1, 2))
        period = Period((1, 1), (2, 1), (supplier,))
        self.assertEqual(optimum([period, period]), 19)
        expensive = period._replace(penalty=(8, 8))
        self.assertEqual(optimum([expensive, period]), 26)
        tight = period._replace(suppliers=(supplier._replace(capacity=3),))
        self.assertEqual(optimum([period, tight]), 26)

    def test_exclusive_choice_cannot_split_a_delivery(self):
        a = Supplier(4, 2, (1, 10))
        b = Supplier(4, 2, (10, 1))
        period = Period((2, 2), (1, 1), (a, b))
        self.assertEqual(optimum([period]), 8)
        self.assertEqual(optimum([period._replace(exclusive=True)]), 24)

    def test_two_customers_share_capacity_in_every_order(self):
        for suite in ("single", "shared", "exclusive"):
            for seed in range(7284, 7287):
                periods = generate(seed, suite)
                expected = optimum(periods)
                table = sorted(mps(periods).splitlines())
                for order in ("original", "reverse", 386275):
                    text = mps(periods, order)
                    self.assertEqual(sorted(text.splitlines()), table)
                    self.assert_highs_optimum(text, expected)


if __name__ == "__main__":
    unittest.main()
