"""Cross-check interval choices and unavoidable loads on the original rows."""

import unittest

from check_peak_loads import Case, Job, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class PeakLoads(KnownOptimum):
    def test_share_one_of_two_intervals(self):
        slots = (range(1), range(1, 3))
        jobs = tuple(Job(w, slots) for w in (4, 4, 5))
        for fixed, best in [((0, 0, 0), 8), ((2, 5, 0), 10), ((8, 8, 8), 16)]:
            case = Case(jobs, fixed)
            self.assertEqual(optimum(case), best)
            self.assert_highs_optimum(mps(case), best)

    def test_large_case_exceeds_the_scan_budget(self):
        for seed in range(661832, 661835):
            case = generate(seed, "wide")
            self.assertEqual(len(case.jobs), 9)
            self.assertTrue(all(len(job.intervals) == 3 for job in case.jobs))
            exact = optimum(case)
            for order in ("original", "reverse", 892469):
                self.assert_highs_optimum(mps(case, order), exact)

    def test_varied_durations_and_unavoidable_loads(self):
        for seed in range(941650, 941656):
            flat = generate(seed, "flat")
            loaded = generate(seed, "fixed")
            self.assertEqual(flat.jobs, loaded.jobs)
            self.assertGreaterEqual(optimum(loaded), optimum(flat))
            for case in (flat, loaded):
                exact = optimum(case)
                for order in ("original", "reverse", 169044):
                    self.assert_highs_optimum(mps(case, order), exact)


if __name__ == "__main__":
    unittest.main()
