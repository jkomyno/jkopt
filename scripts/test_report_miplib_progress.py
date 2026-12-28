import io
import math
import unittest
from contextlib import redirect_stderr

from check_miplib_nodes import limits, options
from report_miplib_progress import (
    GAP_TIMES,
    events,
    families,
    family,
    median_report,
    normalized,
    report,
    summarize,
)

CASE = {
    "manifest": "test",
    "name": "a",
    "sha256": "abc",
    "development": "0",
    "status": "opt",
    "objective": "5",
}


def point(**changes):
    return {
        "name": "a",
        "solver": "jkopt",
        "round": "1",
        "position": "2",
        "manifest": "test",
        "row_order": "original",
        "column_order": "original",
        "limit_s": "1",
        "wall_limit_s": "31",
        "development": "0",
        "reference_status": "opt",
        "reference": "5",
        "objective": "5",
        "bound": "5",
        "gap": "0",
        "solve_s": "0.5",
        "status": "Optimal",
        "accepted": "1",
        "check": "",
        "point_violation": "0",
        "peak_mib": "7.0",
        "sense": "min",
        "first_incumbent_s": "0.2",
        **dict.fromkeys(GAP_TIMES, "0.4"),
        **changes,
    }


def compare(rows, rounds=1):
    return list(report(rows, {"a": CASE}, {"a": "mixed-integer"}, ["original"], rounds))


class Progress(unittest.TestCase):
    def test_paired_replay_accepts_a_common_budget(self):
        files = ["before", "after", "sweep.tsv"]
        _, defaults = options(files)
        self.assertEqual((defaults.rounds, defaults.node_limit), (5, None))
        _, args = options([*files, "--node-limit", "128", "--rounds", "3"])
        self.assertEqual((args.rounds, args.node_limit), (3, 128))
        _, args = options([*files, "--panel", "orion", "--order", "741607", "--median"])
        self.assertEqual(
            (args.panel, args.order, args.median), ("orion", "741607", True)
        )
        _, extra = options([
            *files, "--panel", "orion", "--order", "741608", "--node-limit", "5"
        ])
        self.assertEqual((extra.order, extra.node_limit), ("741608", 5))
        for flags in (
            ["--panel", "orion", "--order", "other", "--node-limit", "5"],
            ["--panel", "orion", "--order", "741608"],
            ["--half", "--median"],
            ["--node-limit", "0"],
            ["--node-limit", str(2**64)],
            ["--node-limit", "1", "--half"],
            ["--rounds", "0"],
        ):
            with self.subTest(flags=flags), redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    options([*files, *flags])

    def test_fixed_work_requires_a_checked_gap_at_every_timeout(self):
        timeout = point(status="TimeLimit", accepted="0", nodes="110")
        rows = [timeout, dict(timeout, nodes="61")]
        self.assertEqual(limits(rows), {"a": 48})
        self.assertEqual(limits(rows, half=True), {"a": 24})
        self.assertEqual(limits(rows, typical=True), {"a": 85})
        for nodes, expected in (("9", 3), ("1", 1)):
            self.assertEqual(limits([dict(timeout, nodes=nodes)], half=True), {"a": expected})
        for change in (
            {"gap": ""},
            {"check": "bad"},
            {"status": "Optimal"},
            {"nodes": "0"},
        ):
            with self.subTest(change=change):
                self.assertEqual(limits([timeout, dict(timeout, **change)]), {})

    def test_raw_and_combined_tables_have_the_same_rows(self):
        raw = point()
        for key in ("manifest", "row_order", "column_order"):
            del raw[key]
        cases = {"a": CASE}
        self.assertEqual(list(normalized([raw], cases)), [point()])
        shuffled = point(row_order="reverse", column_order="reverse")
        self.assertEqual(list(normalized([shuffled], cases)), [shuffled])
        for bad in (
            dict(raw, row_order="reverse"),
            point(manifest="other"),
            dict(raw, name="unknown"),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                list(normalized([bad], cases))
        with self.assertRaises(ValueError):
            list(normalized([raw, dict(raw, extra="1")], cases))

    def test_compare_minimum_and_maximum_root_bounds_in_the_right_direction(self):
        for sense, best in (("min", 5), ("max", 3)):
            before = point(solver="baseline", position="1", sense=sense, root_bound="4")
            after = point(sense=sense, root_bound=str(best), strengthened_bound="5")
            b, a = compare([before, after])[:2]
            self.assertEqual(a["root_bound_wins"], 1)
            self.assertEqual(b["root_bound_wins"], 0)
            self.assertEqual(a["strengthened_bound_pairs"], 0)

    def test_paired_statistics_preserve_repetitions_and_exclude_missing_values(self):
        rows = [
            point(solver="baseline", position="1", objective="7", gap=".3"),
            point(),
            point(round="2", position="1", objective="9", gap=".6"),
            point(solver="baseline", round="2", position="2"),
            point(solver="baseline", round="3", position="1", gap="", bound=""),
            point(round="3"),
        ]
        before, after = compare(rows, rounds=3)[:2]
        for r in (before, after):
            self.assertEqual(r["objective_pairs"], 3)
            self.assertEqual(r["objective_wins"], 1)
            self.assertEqual(r["gap_pairs"], 2)
            self.assertEqual(r["gap_wins"], 1)
            self.assertEqual(r["bound_pairs"], 2)
            self.assertEqual(r["bound_wins"], 0)
            self.assertEqual(r["objective_median_pairs"], 1)
            self.assertEqual(r["objective_median_wins"], 0)
            self.assertEqual(r["gap_median_pairs"], 0)
            self.assertEqual(r["bound_median_pairs"], 0)
        self.assertEqual(before["median_common_gap"], 0.15)
        self.assertEqual(after["median_common_gap"], 0.3)

    def test_median_bounds_use_direction_and_do_not_vote_by_round(self):
        # The second build loses two rounds yet has the better median.
        rows = []
        for i, (a, b) in enumerate([(7, 8), (9, 2), (1, 3)], start=1):
            rows.append(point(solver="baseline", position=str(2 - i % 2),
                              sense="max", round=str(i), root_bound=str(a)))
            rows.append(point(position=str(1 + i % 2), sense="max",
                              round=str(i), root_bound=str(b)))
        before, after = compare(rows, rounds=3)[:2]
        self.assertEqual(before["root_bound_wins"], 2)
        self.assertEqual(before["root_bound_median_wins"], 0)
        self.assertEqual(after["root_bound_median_pairs"], 1)
        self.assertEqual(after["root_bound_median_wins"], 1)

        for row in rows[-2:]:
            row["sense"] = "min"
        with self.assertRaisesRegex(ValueError, "across rounds"):
            compare(rows, rounds=3)

    def test_model_medians_name_losses_and_show_one_sided_coverage(self):
        rows = []
        for i, (a, b) in enumerate([(7, 8), (9, 2), (1, 3)], start=1):
            rows.append(point(solver="baseline", position=str(2 - i % 2),
                              round=str(i), objective=str(a)))
            rows.append(point(position=str(1 + i % 2), round=str(i),
                              objective=str(b), bound="5" if i != 2 else "",
                              gap="", sense="min"))
        for row in rows:
            row.update(dict.fromkeys(GAP_TIMES, ""))
        cases = {"a": CASE}

        def summary():
            return {
                r["metric"]: r
                for r in median_report(rows, cases, ["original"], 3)
            }

        table = summary()
        self.assertEqual(set(table), {"objective", "bound", "gap"})
        self.assertEqual(table["objective"]["baseline"], 7)
        self.assertEqual(table["objective"]["jkopt"], 3)
        self.assertEqual(table["objective"]["change"], "win")
        self.assertEqual(table["bound"]["jkopt_rounds"], 2)
        self.assertEqual(table["bound"]["baseline_rounds"], 3)
        self.assertEqual(table["bound"]["jkopt"], "")
        self.assertEqual(table["bound"]["change"], "baseline-only")
        self.assertEqual(table["gap"]["jkopt_rounds"], 0)
        self.assertEqual(table["gap"]["change"], "baseline-only")
        for r in rows:
            r["sense"] = "max"
        self.assertEqual(summary()["objective"]["change"], "loss")
        with self.assertRaisesRegex(ValueError, "expected jkopt"):
            list(median_report(rows[:-1], cases, ["original"], 3))

    def test_model_medians_keep_rejections_distinct_from_zero_values(self):
        rows = [point(solver="baseline", position="1", status="TimeLimit",
                      accepted="0", check="invalid bound"), point(gap="0")]
        report = list(median_report(rows, {"a": CASE}, ["original"], 1))
        self.assertEqual([r["change"] for r in report], ["jkopt-only"] * 3)
        self.assertEqual(report[-1]["jkopt"], 0)
        self.assertTrue(all(r["order"] == "original" and r["name"] == "a" for r in report))
        rows[-1].update(accepted="0", check="invalid point")
        report = list(median_report(rows, {"a": CASE}, ["original"], 1))
        self.assertEqual([r["change"] for r in report], ["incomplete"] * 3)

    def test_validate_pairs_and_never_fill_missing_times(self):
        before = point(solver="baseline", position="1", **dict.fromkeys(GAP_TIMES, ""))
        rows = compare([before, point()])
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[1]["accepted"], 1)
        self.assertEqual(rows[0]["gap_10pct_s"], "")
        self.assertEqual(rows[0]["gap_10pct_s_count"], 0)
        self.assertEqual(rows[1]["gap_0_01pct_s_count"], 1)
        self.assertEqual(rows[1]["gap_0_01pct_s"], 0.4)

    def test_partial_runs_can_reach_a_target_in_time(self):
        stats = summarize(
            [
                point(
                    status="TimeLimit",
                    accepted="0",
                    solve_s="1.1",
                    gap_0_01pct_s="1.01",
                )
            ]
        )
        self.assertEqual(stats["timeouts"], 1)
        self.assertEqual(stats["late"], 1)
        self.assertEqual(stats["on_time_points"], 0)
        self.assertEqual(stats["gap_0_1pct_s_count"], 1)
        self.assertEqual(stats["gap_0_01pct_s_count"], 0)
        self.assertEqual(stats["first_incumbent_s"], 0.2)

    def test_failed_checks_and_missing_bounds_never_improve_gap_coverage(self):
        bad = point(
            check="reference mismatch", accepted="0", point_violation="0.000000001"
        )
        missing = point(bound="", gap="", accepted="0", status="TimeLimit")
        unread = point(
            status="InputError",
            accepted="0",
            objective="",
            gap="",
            bound="",
            point_violation="",
            solve_s="",
            first_incumbent_s="",
            peak_mib="",
            **dict.fromkeys(GAP_TIMES, ""),
        )
        stats = summarize([point(), bad, missing, unread])
        self.assertEqual(stats["trials"], 4)
        self.assertEqual(stats["first_incumbent_s_count"], 2)
        self.assertEqual(stats["gap_10pct_s_count"], 1)
        self.assertEqual(stats["finite_gaps"], 1)
        self.assertEqual(stats["missing_last"], math.inf)
        self.assertEqual(stats["worst_violation"], 1e-9)
        self.assertEqual(stats["rss_samples"], 3)
        self.assertEqual(stats["failed_checks"], 1)
        self.assertEqual(stats["input_failures"], 1)

    def test_invalid_archive_or_domain(self):
        sample = {
            **CASE,
            "binary": "10",
            "general": "0",
            "continuous": "4",
            "family": "mixed-binary",
        }
        self.assertEqual(families([sample], {"a": CASE}), {"a": "mixed-binary"})
        self.assertEqual(family(3, 0, 0), "pure-binary")
        self.assertEqual(family(3, 1, 0), "pure-integer")
        self.assertEqual(family(0, 0, 1), "continuous")
        for index in (
            [],
            [sample, sample],
            [dict(sample, sha256="xyz")],
            [dict(sample, general="5")],
            [dict(sample, binary="-1")],
        ):
            with self.subTest(index=index), self.assertRaises(ValueError):
                families(index, {"a": CASE})

    def test_nonmonotone_gaps_and_bad_point_evidence(self):
        for row in (
            point(first_incumbent_s="0.45"),
            point(gap_1pct_s=""),
            point(gap_1pct_s="0.1"),
            point(gap_0_01pct_s="0.51"),
            point(gap_10pct_s="nan"),
            point(point_violation="2e-8"),
            point(point_violation=""),
        ):
            with self.subTest(row=row), self.assertRaises(ValueError):
                events(row)

    def test_equal_within_round_wall_limits_cannot_drift_between_rounds(self):
        before = point(solver="baseline", position="1")
        repeated = [
            before,
            point(),
            dict(before, round="2", position="2", wall_limit_s="61"),
            point(round="2", position="1", wall_limit_s="61"),
        ]
        with self.assertRaises(ValueError):
            compare(repeated, rounds=2)

    def test_missing_round_wrong_order_or_unbalanced_pairs(self):
        before = point(solver="baseline", position="1")
        for rows, rounds in (
            ([before, point()], 2),
            ([before, point(column_order="reverse")], 1),
            ([before, point(position="1")], 1),
            ([before, point(), dict(before, round="2"), point(round="2")], 2),
            ([before, point(accepted="0")], 1),
        ):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                compare(rows, rounds)


if __name__ == "__main__":
    unittest.main()
