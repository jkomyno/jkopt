import unittest

import check_early_orders as early
import check_shared_lots as tiny
from test_compare_known_milp import KnownOptimum


class EarlyOrders(KnownOptimum):
    def test_partial_whole_and_adjacent_moves_match_all_joint_plans(self):
        for fee in (1, 4, 8, 11, 12):
            a = tiny.Stage(4, 8, 4, fee, 0, 3, 1)
            b = tiny.Stage(3, 7, 4, 2, 1, 4, 0)
            for caps in ((12, 7, 9), (12, 6, 9), (12, 12, 6)):
                p = tiny.Plan(((a, b),) * 3, caps, False)
                self.assertEqual(early.optimum(p), tiny.optimum(p))
        a = a._replace(setup=1)
        p = tiny.Plan(((a, b),) * 3, (12, 7, 7), True)
        self.assertEqual(early.optimum(p), tiny.optimum(p))

    def test_reduced_cases_match_an_independent_milp(self):
        for suite in early.SUITES:
            for seed in (67161, 67162):
                p = early.generate(seed, suite)
                self.assertEqual(p, early.generate(seed, suite))
                early.optimum(p)
                # Retain the same deficits and the first run, while
                # keeping the independent solve small.
                rows = p.stages[:6]
                caps = tuple(
                    k - sum(s.demand + s.time for s in row[3:])
                    for k, row in zip(p.capacity, rows)
                )
                q = tiny.Plan(tuple(row[:3] for row in rows), caps, p.terminal)
                self.assert_highs_optimum(early.mps(q, seed), early.optimum(q))

    def test_a_relaxation_without_a_matching_plan_is_rejected(self):
        s = tiny.Stage(2, 3, 2, 1, 0, 2, 0)
        p = tiny.Plan(((s, s),) * 2, (4, 3), False)
        with self.assertRaisesRegex(ValueError, "capacity"):
            early.optimum(p)
        with self.assertRaisesRegex(ValueError, "first date"):
            early.optimum(p._replace(capacity=(3, 4)))
        q = s._replace(setup=5)
        with self.assertRaisesRegex(ValueError, "without a deficit"):
            early.optimum(p._replace(stages=((s, s), (q, s))))


if __name__ == "__main__":
    unittest.main()
