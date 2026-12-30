import unittest

from check_adjacent_covers import SUITES, Chain, generate, mps, optimum
from check_costed_covers import Cover, optimum as exhaustive
from test_compare_known_milp import KnownOptimum


class AdjacentCovers(KnownOptimum):
    def test_mask_recurrence_matches_independent_milps(self):
        for suite in SUITES:
            for seed in range(12480, 12484):
                with self.subTest(suite=suite, seed=seed):
                    chain = generate(seed, suite)
                    self.assertGreater(sum(chain.widths), 64)
                    self.assert_highs_optimum(mps(chain, seed), optimum(chain))

    def test_count_is_saturated_only_after_the_quota(self):
        rows = (
            ((-1, -1, 0, 0, 0, 0), -1),
            ((1, 0, -1, 0, 0, 0), 0),
            ((0, 0, 1, 1, -1, 0), 1),
            ((0, 0, 0, 1, 0, -1), 0),
        )
        for quota in range(1, 7):
            model = Cover((4, 8, 1, 2, 1, 2), quota, rows, 18, True, False)
            self.assertEqual(optimum(Chain((2, 2, 2), model)), exhaustive(model))
            self.assertEqual(optimum(Chain((3, 3), model)), exhaustive(model))
        with self.assertRaisesRegex(ValueError, "nonadjacent"):
            optimum(Chain((1,) * 6, model))
        with self.assertRaisesRegex(ValueError, "group sizes"):
            optimum(Chain((1, 2), model))


if __name__ == "__main__":
    unittest.main()
