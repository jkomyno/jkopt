"""Cross-check selected sets and exact cover costs under permutations."""

import unittest

from check_set_covers import Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class SetCovers(KnownOptimum):
    def test_two_smaller_sets_can_beat_the_universal_one(self):
        for price in (4, 8):
            case = Case((price, 2, 3), (0b011, 0b101, 0b111))
            self.assertEqual(optimum(case), min(price, 5))
            self.assert_highs_optimum(mps(case), optimum(case))

    def test_uncovered_demand_is_infeasible(self):
        with self.assertRaisesRegex(ValueError, "uncovered"):
            optimum(Case((1, 3), (0b10, 0)))

    def test_generated_covers_in_all_orders(self):
        for seed in range(936270, 936279):
            self.check_orders(seed, "")

    def test_covers_with_twenty_one_to_twenty_three_choices(self):
        for seed in range(936270, 936273):
            self.check_orders(seed, "wide-")

    def check_orders(self, seed, prefix):
        unit, weighted = (generate(seed, prefix + k) for k in ("unit", "weighted"))
        self.assertEqual(unit.rows, weighted.rows)
        self.assertEqual(len(set(unit.rows)), len(unit.rows))
        self.assertGreaterEqual(optimum(weighted), optimum(unit))
        for case in (unit, weighted):
            best = optimum(case)
            for order in ("original", "reverse", 142713):
                self.assert_highs_optimum(mps(case, order), best)


if __name__ == "__main__":
    unittest.main()
