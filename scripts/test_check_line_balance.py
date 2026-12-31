import unittest

import check_line_balance as line
import check_shared_lots as tiny
from test_compare_known_milp import KnownOptimum


class LineBalance(KnownOptimum):
    def test_capacity_axis_matches_exhaustive_joint_orders(self):
        for suite in tiny.SUITES:
            for seed in range(63802, 63812):
                plan = tiny.generate(seed, suite)
                self.assertEqual(line.optimum(plan), tiny.optimum(plan))

    def test_generated_inputs_match_an_independent_milp_solver(self):
        for suite in line.SUITES:
            for seed in (40201, 40202):
                case = line.generate(seed, suite)
                self.assertEqual(case, line.generate(seed, suite))
                self.assert_highs_optimum(line.mps(case, seed), line.optimum(case))

    def test_no_room_for_an_initial_order(self):
        case = line.generate(40773, "crowded")
        with self.assertRaises(ValueError):
            line.optimum(case._replace(capacity=(0, *case.capacity[1:])))


if __name__ == "__main__":
    unittest.main()
