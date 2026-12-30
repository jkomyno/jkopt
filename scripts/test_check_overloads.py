# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from itertools import product

from check_overloads import SUITES, Capacity, Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class OverloadCases(KnownOptimum):
    def test_all_subsets_match_written_assignments(self):
        for suite in SUITES:
            for seed in range(69180, 69185):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), float(optimum(case)))

    def test_the_cheapest_assignment_can_require_three_jobs_in_a_bin(self):
        case = Case([(Capacity(3, (1, 1, 1, 8)),), (Capacity(1, (10, 10, 10, 1)),)], 1)
        self.assertEqual(optimum(case), 0)
        self.assert_highs_optimum(mps(case), 0)

    def test_assignment_enumeration_is_independent_of_subset_order(self):
        for suite in SUITES:
            case = generate(21405, suite)

            def value(dest, bins=case.bins):
                return sum(
                    max(
                        0,
                        sum(w for w, x in zip(loads, dest, strict=True) if x == b)
                        - limit,
                    )
                    for b, rs in enumerate(bins)
                    for limit, loads in rs
                )

            direct = min(
                value(d) for d in product(range(4), repeat=6) if len(set(d)) == 4
            )
            self.assertEqual(case.scale * optimum(case), direct)


if __name__ == "__main__":
    unittest.main()
