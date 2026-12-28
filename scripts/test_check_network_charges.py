"""Cross-check shipping optima independently of the choice of path flows."""

import unittest

from check_network_charges import Arc, Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class NetworkCharges(KnownOptimum):
    def test_capacity_can_require_both_parallel_arcs(self):
        for limit, best in [(2, 13), (3, 5)]:
            case = Case((-3, 3), (Arc(0, 1, limit, 1, 2), Arc(0, 1, 2, 2, 7)))
            self.assertEqual(optimum(case), best)
            self.assert_highs_optimum(mps(case), best)

    def test_flow_can_use_one_sink_to_reach_another(self):
        case = Case((-3, 2, 1), (
            Arc(0, 1, 3, 2, 3), Arc(1, 2, 1, 0, 1), Arc(0, 2, 1, 1, 8),
        ))
        self.assertEqual(optimum(case), 10)
        self.assert_highs_optimum(mps(case), 10)

    def test_unbalanced_demand_has_no_solution(self):
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            optimum(Case((-1, 2), (Arc(0, 1, 2, 1, 0),)))

    def test_all_orders_and_both_limits(self):
        for seed in range(116307, 116331):
            loose, tight = (generate(seed, label) for label in ("loose", "tight"))
            self.assertEqual(loose.demand, tight.demand)
            self.assertGreaterEqual(optimum(tight), optimum(loose))
            for case in (loose, tight):
                best = optimum(case)
                for order in ("original", "reverse", 918152):
                    self.assert_highs_optimum(mps(case, order), best)


if __name__ == "__main__":
    unittest.main()
