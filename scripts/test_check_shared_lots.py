import unittest

from check_shared_lots import SUITES, Plan, Stage, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class SharedLots(KnownOptimum):
    def test_schedule_prices_match_independent_milps(self):
        for suite in SUITES:
            for seed in range(1827, 1833):
                plan = generate(seed, suite)
                self.assert_highs_optimum(mps(plan, seed), optimum(plan))

    def test_setup_load_can_force_a_split_delivery(self):
        idle = Stage(0, 4, 3, 5, 0, 1, 1)
        first = Stage(1, 1, 3, 4, 0, 5, 1)
        # Six slots at the end cannot hold both full orders.
        # The cheap item needs exactly one unit of early production.
        plan = Plan(
            ((idle, first), (idle._replace(demand=4), first)),
            (4, 6),
            False,
        )
        self.assertEqual(optimum(plan), 19)
        self.assert_highs_optimum(mps(plan), 19)
        with self.assertRaises(ValueError):
            optimum(plan._replace(capacity=(2, 6)))


if __name__ == "__main__":
    unittest.main()
