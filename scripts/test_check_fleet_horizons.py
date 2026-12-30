# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_shared_vehicles as whole
import check_vehicle_volumes as volume
from check_fleet_horizons import LONG, SCALED, SUITES, generate, mps, optimum, scaled
from test_compare_known_milp import KnownOptimum
from test_report_milp_forms import check_saved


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

    def test_extended_calendars_match_an_independent_solver(self):
        for suite in LONG:
            for seed in range(8433, 8436):
                model = generate(seed, suite)
                self.assertGreater(sum(len(d.trucks) for d in model.days), 12)
                self.assert_highs_optimum(mps(model, 981539), optimum(model))

    def test_scaled_calendars_match_an_independent_solver(self):
        for suite in SCALED:
            for seed in range(6391, 6393):
                model = generate(seed, suite)
                larger, factor = scaled(model, seed)
                self.assert_highs_optimum(mps(larger, 74539), factor * optimum(model))

    def test_generated_comparisons(self):
        for name, options, counts in (
            (
                "fleet/shared",
                "--panel fleet --seed 780263 --count 20 --orders original reverse 250919 --nodes 1",
                (360, 360, 57, 57),
            ),
            (
                "fleet/shared-rewrites",
                "--panel fleet --form mixed-complement --seed 142817 --count 20 --orders 823117 172033 --nodes 1",
                (240, 240, 51, 51),
            ),
            (
                "fleet/volume",
                "--panel volume --seed 113513 --count 20 --orders original reverse 903541 --nodes 1",
                (300, 300, 26, 26),
            ),
            (
                "fleet/volume-rewrites",
                "--panel volume --form mixed-complement --seed 930737 --count 20 --orders 481043 105319 --nodes 1",
                (200, 200, 21, 21),
            ),
            (
                "fleet/horizon",
                "--panel horizon --seed 201733 --count 20 --orders original reverse 613519 --nodes 1",
                (420, 420, 3, 3),
            ),
            (
                "fleet/horizon-rewrites",
                "--panel horizon --form mixed-complement --seed 382043 --count 20 --orders 918713 633071 --nodes 1",
                (280, 280, 2, 2),
            ),
            (
                "fleet/horizon-full",
                "--panel horizon --seed 201733 --count 20 --orders original --nodes 4096",
                (140, 140, 140, 140),
            ),
        ):
            check_saved(self, name, options, counts)


if __name__ == "__main__":
    unittest.main()
