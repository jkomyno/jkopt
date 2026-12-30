import unittest

from check_tree_choices import SUITES, Tree, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class TreeChoices(KnownOptimum):
    def test_subtree_costs_match_independent_milps(self):
        for suite in SUITES:
            for seed in range(39117, 39121):
                with self.subTest(suite=suite, seed=seed):
                    tree = generate(seed, suite)
                    self.assert_highs_optimum(mps(tree, seed), optimum(tree))

    def test_full_and_empty_quotas_are_preserved(self):
        for count in (0, 2):
            tree = Tree((-1,), ((-4, 9),), ((),), count, count)
            with self.subTest(count=count):
                self.assert_highs_optimum(mps(tree), optimum(tree))

    def test_sibling_masks_share_the_parent(self):
        # The second child requires the parent, the first excludes it.
        tree = Tree(
            (-1, 0, 0),
            ((1,), (-4,), (-6,)),
            ((), (((1, 1), 1),), (((1, -1), 0),)),
            0, 3,
        )
        self.assertEqual(optimum(tree), -5)
        self.assertEqual(optimum(tree._replace(upper=1)), -4)
        self.assertEqual(optimum(tree._replace(lower=2)), -5)
        with self.assertRaisesRegex(ValueError, "parent"):
            optimum(tree._replace(parents=(-1, 1, 1)))


if __name__ == "__main__":
    unittest.main()
