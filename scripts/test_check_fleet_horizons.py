# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_shared_vehicles as whole
import check_vehicle_volumes as volume
from check_fleet_horizons import BUSY, LONG, POOLS, SCALED, SUITES, generate, mps, optimum, scaled
from saved_milp import check_saved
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

    def test_compatible_products_cannot_borrow_each_others_inventory(self):
        # The first and third orders share a paid visit. Stock for
        # the first product arrives too late to avoid its first penalty.
        truck = whole.Truck(2, (1,))
        day = whole.Date((1, 0, 1), (12, 0, 7), (0, 0, 2), (truck,))
        later = day._replace(demand=(0, 0, 0), supply=(1, 0, 0))
        data = whole.Schedule(1, (1, 1), [day, later], False)
        self.assertEqual(optimum(data), 14)
        self.assertEqual(whole.optimum(data), 14)
        self.assertAlmostEqual(float(optimum(data._replace(sizes=(3, 2)))), 18 + 14 / 3)
        pooled = data._replace(days=[d._replace(supply=(sum(d.supply), 0)) for d in data.days])
        self.assertEqual(optimum(pooled), 1)
        sized = data._replace(sizes=(1, 2, 3))
        # Two thirds of product three fit on the first truck.
        # The second truck finishes that order and carries product one.
        self.assertAlmostEqual(float(optimum(sized)), 14 + 7 / 3)
        with self.assertRaises(ValueError):
            whole.optimum(sized)

    def test_discount_capacity_against_an_independent_solver(self):
        import check_fleet_discounts as discounts

        for suite in discounts.SUITES:
            model = discounts.generate(551819, suite)
            self.assert_highs_optimum(discounts.mps(model, 893117), discounts.optimum(model))

    def test_regular_visits_require_enough_stock_and_space(self):
        import check_fleet_discounts as discounts

        model = discounts.generate(39, "shared")
        first, *later = model.days
        cheap, a, b = first.trucks
        for day in (
            first._replace(supply=(0, 0)),
            first._replace(trucks=(cheap, a._replace(capacity=0), b)),
            first._replace(trucks=(cheap, a, b._replace(fees=cheap.fees))),
        ):
            with self.assertRaises(ValueError):
                discounts.optimum(model._replace(days=[day, *later]))

    def test_busy_calendars_match_an_independent_solver(self):
        for suite in BUSY:
            for seed in range(57181, 57183):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, 941337), optimum(model))

    def test_product_stocks_match_an_independent_solver(self):
        for suite in POOLS:
            for seed in range(617105, 617108):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, 943817), optimum(model))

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
            (
                "calendars/week",
                "--panel long-fleet --seed 907831 --count 20 --nodes 1 --orders original reverse 578111",
                (240, 240, 0, 0),
            ),
            (
                "calendars/mixed",
                "--panel long-fleet --form mixed-complement --seed 584813 --count 20 --nodes 1 --orders 940637 43193",
                (160, 160, 2, 2),
            ),
            (
                "calendars/scale",
                "--panel scaled-fleet --form mixed-complement --seed 781621 --count 20 --nodes 1 --orders 82973 107521",
                (240, 240, 0, 0),
            ),
            (
                "calendars/batch",
                "--panel scaled-fleet --seed 501983 --count 12 --nodes 1 --orders original 741103",
                (144, 144, 0, 0),
            ),
            (
                "calendars/week-full",
                "--panel long-fleet --seed 907831 --count 20 --nodes 4096 --orders original",
                (80, 80, 79, 79),
            ),
        ):
            check_saved(self, name, options, counts)


if __name__ == "__main__":
    unittest.main()
