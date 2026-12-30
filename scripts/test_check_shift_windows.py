# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_start_choices as choices
from check_shift_windows import IRREGULAR, LARGE, SUITES, generate, mps, optimum
from compare_known_milp import highs_objective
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

    def test_large_loads_use_the_original_units(self):
        for suite in LARGE:
            case = generate(671443, suite)
            self.assertGreater(case.limit, 255)
            self.assert_highs_optimum(mps(case), optimum(case))
            small = case._replace(
                jobs=tuple(sorted(case.jobs, key=lambda j: min(j.starts))[:4])
            )
            self.assertEqual(optimum(small), choices.optimum(small))

        # A single extra item makes the first overlapping pair too large.
        jobs = (
            choices.Job(1, 1000, 1, (1, 2)),
            choices.Job(1, 1001, 1, (1, 2)),
        )
        case = choices.Case(jobs, 2000, "direct")
        self.assertEqual(optimum(case), 1)
        self.assertEqual(optimum(case._replace(limit=2001)), 0)

    def test_arbitrary_amounts_and_nearly_equal_loads(self):
        for suite in IRREGULAR:
            case = generate(563471, suite)
            self.assertGreater(case.limit, 255)
            self.assertEqual(case.direct, suite.startswith("direct-"))
            self.assertEqual(case.peak, suite.endswith("-peak"))
            small = case._replace(
                jobs=tuple(sorted(case.jobs, key=lambda j: min(j.starts))[:4])
            )
            self.assertEqual(optimum(small), choices.optimum(small))
            # At 1e-9 the reference solver can report 106 on the
            # first balance model despite a feasible cost of 105.
            # Cross-check the profile optimum with the tighter 1e-10 run.
            self.assertAlmostEqual(highs_objective(mps(case)), optimum(case))

    def test_cached_optima_distinguish_price_and_capacity(self):
        jobs = (choices.Job(1, 200, 0, (1, 2)),) * 2
        for _ in range(2):
            for suite, capacity, expected in (
                ("balances", 399, 3),
                ("direct", 399, 3),
                ("peak", 399, 2),
                ("direct-peak", 400, 1),
                ("balances", 400, 2),
            ):
                case = choices.Case(jobs, capacity, suite)
                self.assertEqual(optimum(case), expected)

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
