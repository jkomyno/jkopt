# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from fractions import Fraction

import check_shared_vehicles as integer
from check_vehicle_volumes import SUITES, Date, Schedule, Truck, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Volumes(KnownOptimum):
    def test_fractional_delivery_and_two_paid_visits(self):
        day = Date((1, 1), (23, 9), (1, 1), (Truck(2, (1,)),))
        model = Schedule(1, (3, 4), [day], False)
        self.assertEqual(optimum(model), Fraction(53, 3))
        self.assert_highs_optimum(mps(model), Fraction(53, 3))
        day = Date((2, 1), (30, 4), (2, 1), (Truck(3, (1,)), Truck(1, (1,))))
        model = Schedule(1, (2, 3), [day], False)
        self.assertEqual(optimum(model), 6)
        self.assert_highs_optimum(mps(model), 6)

    def test_stock_must_be_available_before_the_trip(self):
        early = Date((1, 1), (19, 13), (0, 1), (Truck(3, (1,)),))
        late = Date((0, 0), (7, 5), (1, 0), (Truck(3, (1,)),))
        model = Schedule(1, (2, 3), [early, late], False)
        self.assertEqual(optimum(model), 21)
        with self.assertRaises(ValueError):
            optimum(model._replace(days=[early._replace(supply=(64, 0))]))

    def test_volume_and_whole_quantity_oracles_agree_at_integral_capacities(self):
        for suite in ("shared", "grouped", "copies", "uniform"):
            for seed in range(81001, 81006):
                case = integer.generate(seed, suite)
                self.assertEqual(optimum(case), integer.optimum(case))

    def test_exported_cases_against_independent_solver(self):
        for suite in SUITES:
            for seed in range(77961, 77965):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case, 88391), optimum(case))


if __name__ == "__main__":
    unittest.main()
