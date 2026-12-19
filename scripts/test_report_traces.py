"""Regression tests for the screens and attribution in report_traces.py."""

import unittest
from copy import deepcopy

from report_layer import comparisons as compare_layer
from report_traces import compact, families, family_profiles, summary
from trace_cases import budget_gap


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

    def test_layer_comparison_excludes_cold_round_and_requires_unique_pairs(self):
        rows = [
            dict(
                rows=256, batch=33, device=device, precision="f64", round=i,
                ms=100 if i == 0 else ms + i,
                max_abs_error=error,
            )
            for i in range(8)
            for device, ms, error in (("cuda", 1, 1e-10), ("cpu", 6, 4e-10))
        ]
        (pair,) = compare_layer(rows)
        self.assertEqual(pair[5:7], (-50., -75.))
        for bad in (rows[:-1], [*rows, rows[0]], [dict(rows[0], max_abs_error="nan"), *rows[1:]]):
            with self.assertRaises(ValueError):
                list(compare_layer(bad))

    def test_relative_changes_use_peer_and_worst_error_per_trial(self):
        group = [case() for _ in range(3)]
        for trial, axis in enumerate(("primal", "dual", "gap")):
            group[trial]["jkopt"][axis] = 4e-10
            group[trial]["highs-run"]["gap"] = 8e-10
        result, _ = summary(group, self.labels)
        self.assertEqual(result["time_delta_pct"], -50)
        self.assertEqual(result["error_delta_pct"], -50)
        self.assertEqual(result["primal_delta_pct"], 0)
        self.assertEqual(result["jk_error"], 4e-10)
        self.assertEqual(result["peer_error"], 8e-10)

    def test_rational_primal_requires_both_exports_in_every_round(self):
        group = [case(), case()]
        for row in group:
            row["jkopt"]["rational_primal"] = 1e-12
            row["highs-run"]["rational_primal"] = 4e-12
        result, _ = summary(group, self.labels)
        self.assertEqual(result["rational_primal_delta_pct"], -75)
        del group[1]["jkopt"]["rational_primal"]
        result, _ = summary(group, self.labels)
        self.assertEqual(result["rational_primal_delta_pct"], "-")

    def test_zero_reference_has_no_percentage_and_family_counts_are_separate(self):
        d = case()
        ok, _ = summary([d], self.labels)
        d["highs-run"].update(primal=0, dual=0, gap=0)
        zero, _ = summary([d], self.labels)
        self.assertEqual(zero["error_delta_pct"], "-")
        self.assertEqual(zero["gap_delta_pct"], "-")
        self.assertEqual(zero["peer_error"], 0)
        d["jkopt"]["checked"] = False
        failed, _ = summary([d], self.labels)
        self.assertEqual(failed["time_delta_pct"], "-")
        self.assertEqual(failed["error_delta_pct"], "-")
        (row,) = families([ok, zero, failed], {}, {})
        self.assertEqual((row["time_pairs"], row["error_pairs"]), (2, 1))
        self.assertEqual(row["median_time_delta_pct"], -50)
        self.assertEqual(row["median_error_delta_pct"], 0)

    def test_milp_error_is_normalized_bound_gap(self):
        d = case()
        d["kind"] = "milp"
        d["jkopt"]["bound"] = 4.0
        d["highs-run"]["bound"] = 4.0 - 1e-8
        result, _ = summary([d], self.labels)
        self.assertEqual(result["error_delta_pct"], -100)
        self.assertEqual(result["primal_delta_pct"], "-")
        self.assertAlmostEqual(result["peer_error"], 2.5e-9, places=14)
        del d["highs-run"]["bound"]
        result, _ = summary([d], self.labels)
        self.assertEqual(result["error_delta_pct"], "-")

    def test_rational_gap_prices_both_sides_of_a_box(self):
        # Minimize x² with x = 1 and 0 <= x <= 2. At price zero the
        # lower side enters the bound, at price three the upper side does.
        data = ([1.0], 1.0, [2.0], [0.0], [2.0])
        self.assertEqual(budget_gap(data, [1.0], [2.0]), 0.0)
        self.assertEqual(budget_gap(data, [1.0], [0.0]), 2 / 3)
        self.assertEqual(budget_gap(data, [1.0], [3.0]), 0.5)

    def test_strict_pareto(self):
        d = case()
        result, _ = summary([d], self.labels)
        self.assertEqual(result["time_and_residuals"], "jkopt")
        d["highs-run"]["gap"] = 0
        result, _ = summary([d], self.labels)
        self.assertEqual(result["faster"], "jkopt")
        self.assertEqual(result["time_and_residuals"], "tradeoff")

    def test_account_for_every_trial(self):
        for failure in (
            {"checked": False},
            {"seconds": 0.051},
            {"seconds": float("nan")},
        ):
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
        self.assertEqual(result["time_delta_pct"], "-")
        self.assertEqual(result["error_delta_pct"], "-")

    def test_slow_cases_do_not_dominate_family_sample_shares(self):
        d = case()
        other = case()
        other["jkopt"]["profile"] = {"counts": {"b": 1000}}
        profiles = family_profiles([[d], [other]], self.labels)
        self.assertEqual(
            profiles["lp", "netlib", "netlib", "jkopt"], "62.5% setup | 37.5% solve"
        )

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
            compact(
                "core::iter::fold::<<jkopt::pdlp::simplex::Simplex>::dual_step::{closure#1}>"
            ),
            "simplex::Simplex::dual_step",
        )


if __name__ == "__main__":
    unittest.main()
