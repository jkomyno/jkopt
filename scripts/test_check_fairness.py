# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from itertools import product

from check_fairness import LARGE, SUITES, Case, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class AllocationCases(KnownOptimum):
    def test_utilities_match_all_assignments(self):
        for suite in SUITES:
            for seed in range(4151, 4155):
                case = generate(seed, suite)
                people = len(case.values[0])
                best = 0
                for assignment in product(range(people), repeat=len(case.values)):
                    scores = [0] * people
                    for row, owner in zip(case.values, assignment, strict=True):
                        scores[owner] += row[owner]
                    best = max(best, min(scores))
                self.assertEqual(-case.scale * optimum(case), best)

    def test_optimum_of_written_model(self):
        for suite in SUITES + LARGE:
            for seed in range(5171, 5175):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_recipient_without_utility_forces_zero(self):
        case = Case(((1, 3, 0), (0, 4, 0), (5, 1, 0)), 1)
        self.assertEqual(optimum(case), 0)
        self.assert_highs_optimum(mps(case), 0)


if __name__ == "__main__":
    unittest.main()
