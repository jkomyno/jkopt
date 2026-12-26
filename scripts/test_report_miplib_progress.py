import math
import unittest

from report_miplib_progress import (
    GAP_TIMES,
    events,
    families,
    family,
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
        "first_incumbent_s": "0.2",
        **dict.fromkeys(GAP_TIMES, "0.4"),
        **changes,
    }


def compare(rows, rounds=1):
    return list(report(rows, {"a": CASE}, {"a": "mixed-integer"}, ["original"], rounds))


class Progress(unittest.TestCase):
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
            point(gap_1pct_s=""),
            point(gap_1pct_s="0.1"),
            point(gap_0_01pct_s="0.51"),
            point(gap_10pct_s="nan"),
            point(point_violation="2e-8"),
            point(point_violation=""),
        ):
            with self.subTest(row=row), self.assertRaises(ValueError):
                events(row)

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
