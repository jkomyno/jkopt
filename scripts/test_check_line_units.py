import unittest

import check_line_units as units
from test_compare_known_milp import KnownOptimum


class LineUnits(KnownOptimum):
    def test_unperturbed_charges_preserve_the_price_per_original_unit(self):
        for suite, module in units.SOURCES.items():
            for seed in range(72980, 72988, 2):
                case = units.generate(seed, suite)
                self.assertEqual(case, units.generate(seed, suite))
                original = module.optimum(module.generate(seed, suite))
                self.assertEqual(units.optimum(case), original * case.unit)

    def test_a_second_solver_checks_non_multiple_fees(self):
        changed = 0
        for suite in ("prices", "shortages", "changing", "rebates"):
            for seed in (12871, 12873):
                case = units.generate(seed, suite)
                changed += any(s.setup % case.unit for row in case.plan.stages for s in row)
                self.assert_highs_optimum(units.mps(case, seed), units.optimum(case))
        self.assertEqual(changed, 8)

    def test_a_single_unit_of_missing_capacity_prevents_contraction(self):
        case = units.generate(371190, "long")
        first, *rest = case.plan.capacity
        model = case.plan._replace(capacity=(first - 1, *rest))
        with self.assertRaisesRegex(ValueError, "outside"):
            units.optimum(case._replace(plan=model))


if __name__ == "__main__":
    unittest.main()
