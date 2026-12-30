# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare arrival enumeration with a path basis and a second solver."""

import unittest

from check_branch_flows import (
    DISTRIBUTION,
    LARGE,
    SMALL,
    TERMINALS,
    Arc,
    Case,
    generate,
    mps,
    optimum,
)
from check_network_charges import optimum as enumerate_shortcuts
from test_compare_known_milp import KnownOptimum


class BranchFlows(KnownOptimum):
    def test_all_shortcuts_and_both_directions(self):
        for suite in SMALL:
            for seed in range(680571, 680595):
                case = generate(seed, suite)
                best = optimum(case)
                self.assertEqual(best, enumerate_shortcuts(case))
                if seed < 680575:
                    for order in ("original", "reverse", 579113):
                        self.assert_highs_optimum(mps(case, order), best)

    def test_larger_bills(self):
        for suite in LARGE + TERMINALS + DISTRIBUTION:
            for seed in (904441, 904442):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_no_path_or_wrong_direction(self):
        a = Arc(0, 1, 1, 0, 3)
        for case in (
            Case((-2, 2), (a,)),
            Case((-1, 1), (a, Arc(1, 0, 2, 0, 3))),
            Case((-1, 0), (a,)),
        ):
            with self.assertRaises(ValueError):
                optimum(case)


if __name__ == "__main__":
    unittest.main()
