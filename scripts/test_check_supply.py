# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_supply import SUITES, Period, Vehicle, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Supply(KnownOptimum):
    def test_pay_once_only_for_compatible_deliveries(self):
        period = Period((2, 2), (4, 7), (4,), (Vehicle(4, 5, False),))
        self.assertEqual(optimum([period]), 5)
        separate = period._replace(vehicles=(Vehicle(4, 5, True),))
        self.assertEqual(optimum([separate]), 13)
        self.assertEqual(optimum([separate._replace(stock=(2, 0))]), 19)
        with self.assertRaises(ValueError):
            optimum([period._replace(stock=(2, 2))])

    def test_a_mode_can_mix_streams_in_the_same_family(self):
        period = Period((2, 1, 1), (6, 8, 4), (3, 1), (Vehicle(4, 5, True),))
        self.assertEqual(optimum([period]), 13)
        self.assert_highs_optimum(mps([period]), 13)
        common = period._replace(stock=(4,), vehicles=(Vehicle(4, 5, False),))
        self.assertEqual(optimum([common]), 5)
        self.assert_highs_optimum(mps([common]), 5)

    def test_waiting_cannot_borrow_future_inventory(self):
        first = Period((2, 1), (3, 1), (0,), (Vehicle(3, 3, False),))
        last = Period((0, 0), (6, 2), (3,), first.vehicles)
        self.assertEqual(optimum([first, last]), 10)
        self.assertEqual(optimum([last, first]), 3)

    def test_integer_flow_oracle_matches_continuous_shipments(self):
        for suite in SUITES:
            for seed in range(7101, 7106):
                periods = generate(seed, suite)
                expected = optimum(periods)
                table = sorted(mps(periods).splitlines())
                for order in ("original", "reverse", 31463):
                    text = mps(periods, order)
                    self.assertEqual(sorted(text.splitlines()), table)
                    self.assert_highs_optimum(text, expected)


if __name__ == "__main__":
    unittest.main()
