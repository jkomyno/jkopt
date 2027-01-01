# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Negative controls for the timetable comparison."""

import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import compare_miplib as miplib
from check_timetables import cached, fares, main, models, schedule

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
    def test_public_reference_corrections_are_opt_in(self):
        with patch("check_timetables.read", return_value=MODEL):
            raw, _ = cached("miplib", "ic97_potential")
            audited, _ = cached("miplib", "ic97_potential", exact=True)
            unchanged, _ = cached("miplib", "timtab1")
            same, _ = cached("miplib", "timtab1", exact=True)
        self.assertEqual(raw["objective"], "3941.99993090225")
        self.assertEqual(audited, dict(raw, objective="3942"))
        self.assertEqual(unchanged, same)

    def test_fare_changes_preserve_feasibility_and_leave_offsets_alone(self):
        source = MODEL.replace("obj 1 start 1", "start 1 obj 10000").replace(
            "RHS\n", "    extra obj 0 start -2\nRHS\n    rhs obj 10000\n"
        )
        result = fares(source, 90731, 0.12)
        self.assertEqual(result, fares(source, 90731, 0.12))
        line = next(s for s in result.splitlines() if s.startswith("    phase"))
        value = int(line.split()[-1])
        self.assertTrue(8800 <= value <= 11200)
        self.assertNotEqual(value, 10000)
        self.assertEqual(
            result.replace(f"phase start 1 obj {value}", "phase start 1 obj 10000"),
            source,
        )

    def test_prices_do_not_inherit_the_old_optimum(self):
        with patch("check_timetables.cached", return_value=({}, MODEL)):
            cases = list(models("prices"))
        self.assertEqual(len(cases), 12)
        self.assertTrue(
            all(r["status"] == "best" and not r["objective"] for r, _ in cases)
        )

    def test_bounds_keep_isolated_zero_cost_events(self):
        for flip in (False, True):
            _, text = schedule(6, 4, 1, 3, tiny=True, flip=flip)
            self.assertIn(" bnd e1 ", text)
            self.assertIn("    e1 obj 0\n", text)

    def test_grid_pairs_use_exhaustive_objectives_in_both_coordinate_systems(self):
        specs = []

        def record(seed, events, links, period, *, tiny, flip):
            specs.append((seed, events, links, period, tiny, flip))
            return {}, ""

        with patch("check_timetables.schedule", side_effect=record):
            self.assertEqual(len(list(models("grid", 52677))), 96)
        self.assertEqual({s[1] for s in specs}, {5, 6, 7, 8})
        self.assertTrue(all(s[4] for s in specs))
        for i, (a, b) in enumerate(zip(specs[::2], specs[1::2], strict=True)):
            self.assertEqual(a[0], 52677 + i)
            self.assertEqual(a[:-1], b[:-1])
            self.assertEqual((a[-1], b[-1]), (False, True))
        first = next(models("grid", 52677))
        self.assertEqual(first, schedule(52677, 5, 18, 8, tiny=True))
        self.assertEqual(first[0]["status"], "opt")

    def test_new_networks_have_a_planted_upper_bound_per_seed(self):
        group = list(models("generated", 293813))
        self.assertEqual(len({r["name"] for r, _ in group}), 30)
        self.assertTrue(
            all(r["status"] == "best" and int(r["objective"]) >= 0 for r, _ in group)
        )
        self.assertEqual(group[0], next(models("generated", 293813)))
        self.assertNotEqual(group[0][1], next(models("generated", 293814))[1])

    def check_run(self, result, *, original=MODEL, export=True, iterations=None):
        reference = {"status": "opt", "objective": "1", "original": original}
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "clock.mps"
            path.write_text(MODEL)
            point = Path(tmp) / "solver.tsv"
            if export:
                point.write_text("phase\t1\n")
            with patch.object(miplib, "solve", return_value=result) as solve:
                row = miplib.solve_checked(
                    "unused", path, reference, 16, point, iterations=iterations
                )
                command = solve.call_args.args[0]
                if iterations is None:
                    self.assertNotIn("--iteration-limit", command)
                else:
                    i = command.index("--iteration-limit")
                    self.assertEqual(command[i + 1], str(iterations))
                return row

    def test_pivot_budget_must_be_positive(self):
        for value in ("0", "-1"):
            with patch("sys.argv", ["check_timetables", "--iterations", value]):
                with patch("sys.stderr", new_callable=io.StringIO) as error:
                    with self.assertRaises(SystemExit) as exc:
                        main()
                self.assertEqual(exc.exception.code, 2)
                self.assertIn("--iterations needs a positive integer", error.getvalue())

    def test_pivot_limit_verifies_a_partial_point_without_awarding_a_pass(self):
        trial = dict(status="IterationLimit", objective=1, bound=0, solve_s=0.1)
        row = self.check_run(dict(trial, iterations=31), iterations=31)
        self.assertEqual((row["verified"], row["accepted"], row["gap"]), (1, 0, 1))
        for used, cap in ((31, None), (30, 31), (32, 31), ("", 31)):
            row = self.check_run(dict(trial, iterations=used), iterations=cap)
            self.assertTrue(row["check"])
            self.assertFalse(row["verified"])
        trial.update(status="Optimal", bound=1)
        for used in (0, 30, 31, 32):
            row = self.check_run(dict(trial, iterations=used), iterations=31)
            self.assertEqual(row["accepted"], used <= 31)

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
