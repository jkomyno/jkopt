import unittest

import check_bottlenecks as line
import check_line_balance as inventory
import check_shared_lots as tiny
from test_compare_known_milp import KnownOptimum


class Bottlenecks(KnownOptimum):
    def test_two_load_axes_match_all_joint_inventory_states(self):
        for suite in tiny.SUITES:
            for seed in range(8861, 8870):
                p = tiny.generate(seed, suite)
                cap = [sum(s.limit + s.time for s in stages) for stages in p.stages]
                limited = [i for i, k in enumerate(cap) if k > p.capacity[i]]
                self.assertGreaterEqual(len(limited), 2)
                for i in (limited[0], limited[-1]):
                    cap[i] = p.capacity[i]
                p = p._replace(capacity=tuple(cap))
                self.assertEqual(line.optimum(p), inventory.optimum(p))

    def test_two_scarce_periods_match_independent_milp(self):
        for suite in line.SUITES:
            for seed in (74176, 74177):
                plan = line.generate(seed, suite)
                self.assertEqual(plan, line.generate(seed, suite))
                # Keep the independent MILP small, retaining both dates.
                subset = plan._replace(stages=tuple(row[:3] for row in plan.stages))
                self.assert_highs_optimum(line.mps(subset, seed), line.optimum(subset))

    def test_any_other_scarce_capacity_invalidates_the_relaxation(self):
        plan = line.generate(98272, "long")
        with self.assertRaises(ValueError):
            line.optimum(plan._replace(capacity=(0, *plan.capacity[1:])))


if __name__ == "__main__":
    unittest.main()
