import unittest

from check_costed_covers import SUITES, Cover, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class CostedCover(KnownOptimum):
    def test_subsets_match_direct_and_projected_milps(self):
        for suite in SUITES:
            for seed in range(3216, 3224):
                model = generate(seed, suite)
                self.assert_highs_optimum(mps(model, seed), optimum(model))

    def test_an_extra_item_can_be_cheaper_than_any_minimum_size_cover(self):
        # Choosing the first item requires the other cheap item as well.
        case = Cover((1, 2, 9), 1, (((1, -1, 0), 0), ((-1, 1, 0), 0)), 9, True, True)
        self.assertEqual(optimum(case), 3)
        self.assert_highs_optimum(mps(case), 3)
        with self.assertRaises(ValueError):
            optimum(case._replace(budget=2))


if __name__ == "__main__":
    unittest.main()
