"""Regression tests for the screens and attribution in report_traces.py."""

import unittest
from copy import deepcopy

from report_traces import compact, family_profiles, summary


def case():
    run = {
        "status": "Optimal",
        "seconds": 0.01,
        "checked": True,
        "objective": 4.0,
        "primal": 1e-10,
        "dual": 1e-10,
        "gap": 1e-11,
        "profile": {"status": "Optimal", "counts": {"a": 3, "b": 1}},
    }
    peer = dict(run, seconds=0.02)
    return dict(
        suite="netlib",
        kind="lp",
        name="case",
        round=0,
        limit=0.05,
        tolerance=1e-8,
        jkopt=run,
        **{"highs-run": peer},
    )


class TraceTest(unittest.TestCase):
    def setUp(self):
        self.labels = {"a": "solve", "b": "setup"}

    def test_strict_pareto(self):
        d = case()
        result, _ = summary([d], self.labels)
        self.assertEqual(result["time_and_residuals"], "jkopt")
        d["highs-run"]["gap"] = 0
        result, _ = summary([d], self.labels)
        self.assertEqual(result["faster"], "jkopt")
        self.assertEqual(result["time_and_residuals"], "tradeoff")

    def test_account_for_every_trial(self):
        for failure in ({"checked": False}, {"seconds": 0.051}, {"seconds": float("nan")}):
            d = case()
            bad = deepcopy(d)
            bad["round"] = 1
            bad["jkopt"].update(failure)
            result, trials = summary([d, bad], self.labels)
            self.assertEqual(len(trials), 4)
            self.assertEqual(result["faster"], "-")
            self.assertEqual(result["jk_pass"], 0)

    def test_objective_disagreement(self):
        d = case()
        d["highs-run"]["objective"] += 0.1
        result, _ = summary([d], self.labels)
        self.assertEqual(result["faster"], "objective mismatch")
        self.assertEqual(result["jk_over_ref"], "-")

    def test_slow_cases_do_not_dominate_family_sample_shares(self):
        d = case()
        other = case()
        other["jkopt"]["profile"] = {"counts": {"b": 1000}}
        profiles = family_profiles([[d], [other]], self.labels)
        self.assertEqual(profiles["lp", "netlib", "netlib", "jkopt"], "62.5% setup | 37.5% solve")

    def test_unstable_latency_is_not_separated(self):
        d = case()
        other = deepcopy(d)
        other["round"] = 1
        other["jkopt"]["seconds"] = 0.023
        result, _ = summary([d, other], self.labels)
        self.assertEqual(result["faster"], "jkopt")
        self.assertEqual(result["separated"], 0)

    def test_no_comparison_after_reader_failure(self):
        d = case()
        d["highs-run"] = {"status": "Exit3"}
        result, rows = summary([d], self.labels)
        self.assertEqual(result["ref_samples"], 0)
        self.assertEqual(result["jk_excess_ms"], "-")
        self.assertEqual(rows[1]["status"], "Exit3")

    def test_iterator_label_preserves_owner(self):
        self.assertEqual(
            compact("core::iter::fold::<<jkopt::pdlp::simplex::Simplex>::dual_step::{closure#1}>"),
            "simplex::Simplex::dual_step",
        )


if __name__ == "__main__":
    unittest.main()
