# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_shared_vehicles as whole
import check_vehicle_volumes as volume
from check_fleet_horizons import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class FleetHorizons(KnownOptimum):
    def test_explicit_delivery_loads_agree_with_joint_table(self):
        for suite in whole.SUITES:
            for seed in range(9411, 9415):
                case = whole.generate(seed, suite)
                self.assertEqual(optimum(case), whole.optimum(case))

    def test_fractional_cases_agree_with_enumerated_customer_schedules(self):
        for suite in ("partial", "changes", "bundles"):
            for seed in range(7131, 7139):
                model = generate(seed, suite)
                short = model._replace(days=model.days[:2])
                self.assertEqual(optimum(short), volume.optimum(short))

    def test_full_calendars_match_an_independent_solver(self):
        for suite in SUITES:
            for seed in range(1827, 1831):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, 283091), optimum(model))


if __name__ == "__main__":
    unittest.main()
