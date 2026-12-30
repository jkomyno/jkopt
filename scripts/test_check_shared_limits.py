from check_shared_limits import SUITES, Case, Site, generate, mps, optimum, production
from test_compare_known_milp import KnownOptimum


class SharedLimits(KnownOptimum):
    def test_capacity_is_paid_once_and_surplus_can_be_idle(self):
        site = Site(4, 5, (2,), ((3, 5), (1, 2)))
        self.assertEqual(production(site), [(0, 0), (1, -3), (2, -5), (3, -10), (4, -13)])
        case = Case((7,), (site, site))
        self.assertEqual(optimum(case), -10)
        self.assert_highs_optimum(mps(case), -10)

    def test_exact_costs_with_multiple_limits(self):
        for suite in SUITES:
            for seed in range(330101, 330105):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))
