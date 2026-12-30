import unittest

from check_spacing import SUITES, Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Spacing(KnownOptimum):
    def test_tight_line_skips_a_cheapest_job(self):
        for seed in range(24):
            case = generate(seed, "tight")
            self.assertEqual(optimum(case), min(case.prices) - sum(case.prices))

    def test_missing_pairs_can_share_a_coordinate(self):
        windows = ((0, 3),) * 3
        partial = Case((7, 3, 5), windows, ((), (3,), (0, 3)))
        self.assertEqual(optimum(partial), -15)
        full = partial._replace(distances=((), (3,), (3, 3)))
        self.assertEqual(optimum(full), -12)
        self.assertEqual(optimum(full._replace(windows=((0, 6),) * 3)), -15)

    def test_cost_and_window_controls_match_the_order_enumeration(self):
        for suite in SUITES:
            for seed in (310849, 310850, 310851):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case, seed), optimum(case))


if __name__ == "__main__":
    unittest.main()
