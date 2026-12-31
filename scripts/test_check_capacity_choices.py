"""Compare the capacity reference with exhaustive search and independent MILPs."""

from check_capacity_choices import SUITES, generate, mps, optimum
from check_peak_loads import Case, optimum as exhaustive
from test_compare_known_milp import KnownOptimum


class CapacityChoices(KnownOptimum):
    def test_all_resource_patterns_and_half_splits(self):
        for suite in SUITES:
            case = generate(971413, suite)
            for count in (4, 5):
                small = Case(case.jobs[:count], case.fixed)
                self.assertEqual(optimum(small), exhaustive(small), suite)
            value = optimum(case)
            for order in ("original", 924765):
                self.assert_highs_optimum(mps(case, order), value)

    def test_task_order_and_fixed_loads(self):
        for suite in SUITES:
            case = generate(475649, suite)
            tasks = tuple(reversed(case.jobs))
            self.assertEqual(optimum(case), optimum(Case(tasks, case.fixed)))
            self.assertEqual(optimum(Case((), case.fixed)), max(case.fixed))
