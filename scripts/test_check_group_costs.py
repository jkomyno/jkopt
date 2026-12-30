# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_group_costs import generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class GroupCosts(KnownOptimum):
    def test_listed_groupings_match_direct_model(self):
        for seed in range(843973, 843981):
            for suite in ("groups", "shares"):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_rounding_bound_keeps_a_feasible_witness(self):
        for seed in range(543773, 543809):
            self.assertGreater(optimum(generate(seed, "rounding")), 0)


if __name__ == "__main__":
    unittest.main()
