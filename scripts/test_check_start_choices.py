"""Cross-check starting slots, cumulative resource balances and delay charges."""

import unittest

from check_start_choices import Case, Job, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class StartChoices(KnownOptimum):
    def test_move_the_long_job_later(self):
        # Both prefer time 1. Delaying the long job costs one unit and
        # lets the other job avoid a delay of three.
        jobs = (Job(3, 1, 2, (1, 3)), Job(1, 1, 1, (1, 4)))
        for suite in ("direct", "balances", "peak"):
            case = Case(jobs, 1, suite)
            self.assertEqual(optimum(case), 1)
            self.assert_highs_optimum(mps(case), 1)

    def test_cumulative_and_direct_loads_agree_in_every_order(self):
        for seed in range(527031, 527035):
            reference = optimum(generate(seed, "direct"))
            for suite in ("direct", "balances", "peak"):
                case = generate(seed, suite)
                exact = optimum(case)
                if suite == "peak":
                    self.assertLessEqual(exact, reference)
                else:
                    self.assertEqual(exact, reference)
                for order in ("original", "reverse", 297114):
                    self.assert_highs_optimum(mps(case, order), exact)

    def test_separate_shifts_add_costs_and_share_capacity(self):
        cases = [(seed, 4, "shifts") for seed in range(921, 924)]
        for seed, count, suite in [*cases, (924, 16, "long")]:
            case = generate(seed, suite)
            keys = range(count * seed, count * (seed + 1))
            cost = sum(optimum(generate(k, "balances")) for k in keys)
            self.assertEqual(optimum(case), cost)
            for order in ("original", "reverse", 612831):
                self.assert_highs_optimum(mps(case, order), cost)

    def test_touching_windows_share_a_peak(self):
        jobs = (Job(2, 1, 0, (1,)), Job(2, 1, 1, (3,)))
        self.assertEqual(optimum(Case(jobs, 1, "balances")), 3)
        self.assertEqual(optimum(Case(jobs, 1, "peak")), 2)

    def test_full_windows_on_one_machine(self):
        for seed in range(792, 795):
            case = generate(seed, "machine")
            self.assertGreater(sum(len(j.starts) - 1 for j in case.jobs), 256)
            expected = optimum(case)
            for order in ("original", "reverse", 541832):
                self.assert_highs_optimum(mps(case, order), expected)

    def test_capacity_windows_agree_with_full_start_enumeration(self):
        for seed in range(604, 607):
            case = generate(seed, "windows")
            direct = generate(seed, "direct-windows")
            self.assertEqual(direct.jobs, case.jobs)
            expected = optimum(case)
            self.assert_highs_optimum(mps(case, "reverse"), expected)
            self.assert_highs_optimum(mps(direct, 843), expected)

    def test_shared_delay_windows_with_both_resource_encodings(self):
        for seed in range(604, 607):
            shared = generate(seed, "peak-windows")
            direct = generate(seed, "direct-peak-windows")
            private = generate(seed, "windows")
            self.assertEqual(direct.jobs, shared.jobs)
            self.assertEqual(shared.jobs, private.jobs)
            expected = optimum(shared)
            self.assertLessEqual(expected, optimum(private))
            self.assert_highs_optimum(mps(shared, "reverse"), expected)
            self.assert_highs_optimum(mps(direct, 843), expected)

    def test_no_choice_can_fit(self):
        jobs = (Job(2, 1, 0, (1,)), Job(3, 1, 0, (2,)))
        with self.assertRaises(ValueError):
            optimum(Case(jobs, 1, "balances"))


if __name__ == "__main__":
    unittest.main()
