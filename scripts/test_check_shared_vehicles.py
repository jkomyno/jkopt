# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_shared_vehicles import (
    SUITES,
    Date,
    Schedule,
    Truck,
    generate,
    loads,
    mps,
    optimum,
)
from test_compare_known_milp import KnownOptimum


class SharedVehicles(KnownOptimum):
    def test_charge_a_customer_once_and_exclude_the_other_mode(self):
        day = Date(
            (1, 1, 1, 0, 1, 0), (12, 1, 7, 6, 9, 10), (3, 1), (Truck(6, (3, 6)),)
        )
        for duplicate in [False, True]:
            data = Schedule(2, (2, 3), [day], duplicate)
            self.assertEqual(optimum(data), 11)
            self.assert_highs_optimum(mps(data), 11)
        with self.assertRaises(ValueError):
            list(loads(Truck(5, (4, 2)), 2, (2, 3), 6))

    def test_reordered_and_repeated_rows_preserve_the_optimum(self):
        for seed in range(78089, 78094):
            expected = {}
            for suite in SUITES:
                model = generate(seed, suite)
                expected[suite] = optimum(model)
                for order in ["original", "reverse", 83931]:
                    self.assert_highs_optimum(mps(model, order), expected[suite])
            self.assertEqual(expected["grouped"], expected["copies"])


if __name__ == "__main__":
    unittest.main()
