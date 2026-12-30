# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_start_choices as choices
from check_shift_windows import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class OverlappingShifts(KnownOptimum):
    def test_irregular_windows_and_two_objectives(self):
        for seed in range(11941, 11961):
            for suite in ("balances", "direct-peak"):
                small = choices.generate(seed, suite)
                self.assertEqual(optimum(small), choices.optimum(small))

    def test_window_profiles_against_branch_and_bound(self):
        for seed in (614787, 614788):
            for suite in SUITES:
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))

    def test_equal_footprints_can_have_different_priorities(self):
        for seed in range(731373, 731379):
            for suite in ("paired", "paired-peak"):
                case = generate(seed, suite)
                self.assertEqual(case.peak, suite == "paired-peak")
                small = case._replace(
                    jobs=tuple(sorted(case.jobs, key=lambda j: min(j.starts))[:4])
                )
                self.assertEqual(optimum(small), choices.optimum(small))

    def test_an_earlier_long_job_still_occupies_future_slots(self):
        jobs = (
            choices.Job(7, 2, 1, (1,)),
            choices.Job(1, 1, 3, (3,)),
            choices.Job(2, 2, 6, (6, 8)),
        )
        case = choices.Case(jobs, 3, "balances")
        self.assertEqual(optimum(case), 2)
        with self.assertRaises(ValueError):
            optimum(case._replace(limit=2))


if __name__ == "__main__":
    unittest.main()
