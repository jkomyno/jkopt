"""Verify the area certificate separately from the scheduling solver."""

from check_interval_tilings import SUITES, Tiling, generate, mps, optimum
from check_peak_loads import Job
from test_compare_known_milp import KnownOptimum


class Tilings(KnownOptimum):
    def test_area_in_all_suites(self):
        for suite in SUITES:
            for seed in range(381142, 381166):
                case = generate(seed, suite)
                self.assertGreater(optimum(case), 0)
                self.assertGreater(len(case.fixed), 64)
                self.assertLessEqual(sum(len(j.intervals) for j in case.jobs), 4095)
                for job in case.jobs:
                    self.assertGreater(job.load, 0)
                    self.assertEqual(len({len(x) for x in job.intervals}), 1)

    def test_highs_on_restricted_placements_with_the_same_area(self):
        for suite in SUITES:
            case = generate(528185, suite)
            restricted = []
            for job, start in zip(case.jobs, case.starts, strict=True):
                keep = tuple(x for x in job.intervals if x.start == start or x == job.intervals[0])
                restricted.append(Job(job.load, keep))
            smaller = case._replace(jobs=tuple(restricted))
            self.assert_highs_optimum(mps(smaller, 775343), optimum(case))

    def test_missing_and_overloaded_starts(self):
        job = Job(5, (range(0, 2), range(2, 4)))
        case = Tiling((job, job), (0,) * 4, (0, 2))
        self.assertEqual(optimum(case), 5)
        for starts in [(0, 0), (0, 1), (0,)]:
            with self.assertRaises(ValueError):
                optimum(case._replace(starts=starts))
