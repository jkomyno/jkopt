# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Negative controls for the timetable comparison."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import check_timetables as timetables

MODEL = """NAME clock
ROWS
 N obj
 E start
COLUMNS
    phase obj 1 start 1
RHS
    rhs start 1
ENDATA
"""


class TimetableTest(unittest.TestCase):
    def check_run(self, result, *, original=MODEL, export=True):
        reference = {"status": "opt", "objective": "1", "original": original}
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "clock.mps"
            path.write_text(MODEL)
            point = Path(tmp) / "solver.tsv"
            if export:
                point.write_text("phase\t1\n")
            with patch.object(timetables, "solve", return_value=result):
                return timetables.run("unused", path, reference, 16, point)

    def test_missing_points_and_invalid_bounds_never_get_gap_credit(self):
        for bound, error in [(0, False), (2, True)]:
            result = self.check_run({"status": "TimeLimit", "bound": bound, "gap": 1})
            self.assertEqual(bool(result["check"]), error)
            self.assertNotIn("gap", result)
            self.assertFalse(result["verified"])
            self.assertFalse(result["accepted"])

    def test_original_rows_and_export_are_required_even_for_closed_gaps(self):
        data = {"status": "Optimal", "objective": 1, "bound": 1, "solve_s": 0.1}
        self.assertTrue(self.check_run(data.copy())["accepted"])
        for options in (
            {"export": False},
            {"original": MODEL.replace("rhs start 1", "rhs start 2")},
        ):
            result = self.check_run(data.copy(), **options)
            self.assertTrue(result["check"])
            self.assertNotIn("gap", result)
            self.assertFalse(result["accepted"])

    def test_late_optimum_keeps_point_evidence_only(self):
        data = {"status": "Optimal", "objective": 1, "bound": 1, "solve_s": 1.01}
        result = self.check_run(data)
        self.assertTrue(result["verified"])
        self.assertEqual(result["gap"], 0)
        self.assertFalse(result["accepted"])


if __name__ == "__main__":
    unittest.main()
