# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_group_costs import generate, mps, optimum, partition_cost, partitions
from test_compare_known_milp import KnownOptimum


class GroupCosts(KnownOptimum):
    def test_listed_groupings_match_direct_model(self):
        for seed in range(843973, 843981):
            for suite in ("groups", "shares"):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_partition_prices_match_labelled_groupings(self):
        for seed in range(8301, 8333):
            case = generate(seed, "groups")
            self.assertEqual(partition_cost(case), optimum(case))
        for sizes, expected in (
            ((3,) * 4, 15400),
            ((2,) * 5, 945),
            ((3, 2, 2, 2, 2), 17325),
        ):
            jobs = tuple(range(sum(sizes)))
            self.assertEqual(sum(1 for _ in partitions(sizes, jobs)), expected)

    def test_balanced_means_and_asymmetric_resource_profiles(self):
        for seed in range(9230, 9240):
            self.assertGreater(optimum(generate(seed, "balanced")), 0)
        for suite in ("varied", "twins"):
            case = generate(91300, suite)
            self.assert_highs_optimum(mps(case), optimum(case))

    def test_rounding_bound_keeps_a_feasible_witness(self):
        for seed in range(543773, 543809):
            self.assertGreater(optimum(generate(seed, "rounding")), 0)


if __name__ == "__main__":
    unittest.main()
