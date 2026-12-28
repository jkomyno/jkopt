"""Check the CBF reader and every solver's dual mapping against the shared conic check."""

import csv
import io
import os
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import audit_plate_bounds as plates
import bench_binary
import cbf
import numpy as np
import trace_cases
from compare_cblib import ADAPTERS, Score, check, main, model, run_jkopt, score, solve
from scipy import sparse

# max x0 + x1 - x2 - x5 with x0 free, x1 >= 0, (x2, x3, x4) in Q and (x5, x6, x7) in QR,
# x3 = 1, x7 = 2, x4 >= 0.5, x6 <= 1, (3 - x0, x1, x0) in Q, (x0 + 1, 1, x1) in QR and a
# free row x0 + x1. Every cone code appears on a variable or a constraint.
CBF = """VER
3

OBJSENSE
MAX

VAR
8 4
F 1
L+ 1
Q 3
QR 3

CON
11 6
L= 2
L+ 1
L- 1
Q 3
QR 3
F 1

OBJACOORD
4
0 1.0
1 1.0
2 -1.0
5 -1.0

ACOORD
13
0 3 1.0
1 7 1.0
2 4 1.0
3 6 1.0
4 0 -1.0
5 1 1.0
6 0 1.0
7 0 1.0
9 1 1.0
10 0 1.0
10 1 1.0
0 3 0.0
1 7 0.0

BCOORD
7
0 -1.0
1 -2.0
2 -0.5
3 -1.0
4 3.0
7 1.0
8 1.0
"""
OPTIONS = SimpleNamespace(tolerance=1e-6, time_limit=10.0, precision="f64", device="cpu")
CASE = {"objective": ""}


class CblibTest(unittest.TestCase):
    def setUp(self):
        self.model = model(cbf.read(CBF))

    def test_reader_rejects_models_outside_the_cone_model(self):
        for extra in ("INT\n1\n0\n", "PSDVAR\n1\n2\n"):
            with self.subTest(extra=extra), self.assertRaises(cbf.Unsupported):
                cbf.read(CBF + "\n" + extra)
        with self.assertRaises(cbf.Unsupported):
            cbf.read(CBF.replace("QR 3\n\nCON", "EXP 3\n\nCON"))

    def test_large_plate_controls_cover_both_structures_and_preserve_timeouts(self):
        for panel, names, limit in (("large", ("qssp90", "qssp180"), 10),
                                    ("linked", ("nql180",), 35),
                                    ("partial", ("nql180", "qssp180"), 0.5)):
            with self.subTest(panel=panel):
                self.check_plate_controls(panel, names, limit)

    def check_plate_controls(self, panel, names, limit):
        output = io.StringIO()
        timeout = ("TimeLimit", False, limit + 0.1, None, None)
        with patch.object(plates.cb, "load", return_value=self.model), \
                patch.object(plates.cb, "run_jkopt", return_value=timeout) as run:
            plates.controls((Path("a"), Path("b")), csv.writer(output), panel=panel)
        self.assertTrue(all(call.args[2].time_limit == limit for call in run.call_args_list))
        rows = list(csv.DictReader(io.StringIO(output.getvalue())))
        self.assertCountEqual(
            [(r["model"], r["change"], r["solver"]) for r in rows],
            [(name, change, solver) for name in names
             for change in ("scale_8", "scale_20", "radius_0.25", "radius_3")
             for solver in ("before", "after")],
        )
        self.assertTrue(all(r["status"] == "TimeLimit" and r["verified"] == "False" for r in rows))

    def test_control_seed_only_changes_row_scaling(self):
        def matrices(seed):
            timeout = ("TimeLimit", False, 36., None, None)
            with patch.object(plates.cb, "load", return_value=self.model), \
                    patch.object(plates.cb, "run_jkopt", return_value=timeout) as run:
                plates.controls((Path("a"), Path("b")), csv.writer(io.StringIO()),
                                panel="linked", scale_seed=seed)
            return [call.args[1].a.toarray() for call in run.call_args_list[::2]]

        original = matrices(42)
        fresh = matrices(936047)
        for i, repeat in enumerate(matrices(42)):
            np.testing.assert_array_equal(original[i], repeat)
            self.assertEqual(np.array_equal(original[i], fresh[i]), i >= 2)

    def test_control_rejects_points_that_only_pass_after_undoing_the_scale(self):
        def residuals(model, x, y):
            return (0. if model is self.model else 1., 0., 0., 0., 0.)

        result = ("Optimal", True, 0.1, np.zeros_like(self.model.c), np.zeros_like(self.model.b))
        output = io.StringIO()
        with patch.object(plates.cb, "load", return_value=self.model), \
                patch.object(plates.cb, "run_jkopt", return_value=result), \
                patch.object(plates.cb, "check", side_effect=residuals):
            plates.controls((Path("a"), Path("b")), csv.writer(output), panel="linked")
        rows = list(csv.DictReader(io.StringIO(output.getvalue())))
        self.assertEqual(len(rows), 8)
        for row in rows:
            self.assertEqual(row["kkt_pass"], "False", row["change"])
            self.assertEqual(row["verified"], "False", row["change"])

    def check(self, name, flip=False):
        status, ok, seconds, x, y = solve(name, self.model, 1e-9, 10.0)
        return score(self.model, CASE, (status, ok, seconds, x, -y if flip else y), OPTIONS)

    def test_nearly_dependent_balance_rejects_spurious_numerical_pass(self):
        raw = cbf.Cbf("MAX", 2, 3, [("F", 2)], [("L=", 2), ("L-", 1)], [(0, 1)], 0,
                      [(0, 0, 1), (0, 1, -1), (1, 0, 1), (1, 1, -1 - 2**-40), (2, 0, 1)],
                      [(2, -1)])
        case = {"objective": "1", "sha256": "test"}
        result = ("Optimal", True, 0.1, [1., 1.], [0., 0., -1.])
        with patch("compare_cblib.objective_bounds", return_value={"test": (0., 0.)}):
            row = score(model(raw), case, result, OPTIONS)
            self.assertTrue(row.kkt_pass)
            self.assertEqual(row.objective_error, 0.)
            self.assertEqual(row.bound_error, 0.5)
            self.assertFalse(row.verified)
            unpinned = score(model(raw), dict(case, sha256="other"), result, OPTIONS)
            self.assertIsNone(unpinned.bound_error)
            self.assertTrue(unpinned.verified)

    def test_rational_bounds_correct_a_violated_unit_ball(self):
        # x0 + t = 0, ||x|| <= 1. Both the proposed load and tail are infeasible.
        b = sparse.csr_matrix([[1., 0., 0.]])
        matrix = {(0, 0): Fraction(1), (0, 3): Fraction(1)}
        inverse = plates.inverse_bound(b, [matrix])
        lo, hi = plates.enclose(matrix, inverse, [1.01, 0., 0., -1.02], [1.])
        self.assertEqual(lo, -1)
        self.assertGreaterEqual(hi, -1)
        self.assertLess(hi, 0)
        with self.assertRaises(ValueError):
            plates.inverse_bound(b, [{(0, 0): Fraction(2)}])
        with self.assertRaises(ValueError):
            plates.enclose(matrix, inverse, [1., 0., 0., -1.], [-1.])

    def test_mixed_inverse_checks_boundary_and_signs(self):
        # A two-column grid has only the vertical difference.
        entries = {(i, 3 * (3 * (i // 2) + i % 2) + 2): Fraction(1, 8) for i in range(8)}
        entries.update({(i, 3 * (3 * (2 + i // 2) + i % 2) + 2): Fraction(-1, 8)
                        for i in range(4)})
        self.assertEqual(plates.mixed_inverse(entries, 2), 16)
        with self.assertRaises(ValueError):
            plates.mixed_inverse({**entries, (7, 2): Fraction(1)}, 2)
        entries[0, 20] *= -1
        with self.assertRaises(ValueError):
            plates.mixed_inverse(entries, 2)

    def test_linked_disk_replays_the_free_component_and_load(self):
        # (X-Y)/2 = t and ((X-Y)/2, Z) is in the unit disk.
        raw = cbf.Cbf("MIN", 6, 6, [("F", 6)], [("L=", 2), ("Q", 3), ("L=", 1)],
                      [(3, -1)], 0, [(0, 0, 0.5), (0, 1, -0.5), (0, 3, -1),
                      (1, 0, 0.5), (1, 1, -0.5), (1, 4, -1), (2, 5, 1),
                      (3, 4, 1), (4, 2, 1), (5, 5, 1)], [(5, -1)])
        x = np.array([3., 1., 0., 1.01, 1., 1.])
        y = np.array([1.])
        self.assertEqual(plates.linked_disks(raw, model(raw), x, y), (-1, -1))
        with self.assertRaises(ValueError):
            plates.linked_disks(raw, model(raw), x, -y)
        with self.assertRaises(ValueError):
            plates.linked_disks(raw._replace(a=raw.a[:-1]), model(raw), x, y)

    def test_exact_decimal_coordinates(self):
        text = CBF.replace("0 3 1.0", "0 3 -0.1")
        self.assertEqual(cbf.read(text, number=Fraction).a[0][-1], Fraction(-1, 10))
        self.assertNotEqual(cbf.read(text).a[0][-1], Fraction(-1, 10))

    def test_nested_reference_has_a_primal_and_dual_witness(self):
        for case, raw in trace_cases.nested(None):
            m = model(raw)
            x, y = np.zeros(raw.n), np.zeros(raw.m)
            count = raw.n // 10
            for i in range(count):
                j, r = 10 * i, 7 * i
                a, b = -m.b[r + 2 : r + 4]
                weight = m.c[j + 2]
                value = max((a + b) / 2, -m.b[7 * count + i])
                e, f = value - a, value - b
                t = e * e + f * f
                x[j : j + 10] = [value, t, t * t, 0.5, t, e, f, 0.5, t * t, t]
                # The outer square prices the inner loss at 2*w*t.
                q = 2 * weight * t
                y[r : r + 7] = [2 * q * t, q, -2 * e * q, -2 * f * q, q * t, weight, -q]
                y[7 * count + i] = 2 * q * (e + f)
            *errors, obj = check(m, x, y)
            self.assertLess(max(errors), 1e-12, case["name"])
            self.assertEqual(obj, case["objective"], case["name"])

    def test_every_solver_point_passes_the_shared_check(self):
        objectives = []
        for name in ADAPTERS:
            with self.subTest(name=name):
                result = self.check(name)
                self.assertTrue(result.verified, result)
                objectives.append(result.objective)
        self.assertLess(max(objectives) - min(objectives), 1e-5)

    def test_jkopt_point_passes_the_shared_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            binary = bench_binary.build(directory, "cblib")
            for method in ("pdhg", "auto"):
                options = SimpleNamespace(**vars(OPTIONS), method=method)
                with tempfile.TemporaryDirectory() as work:
                    result = run_jkopt(binary, self.model, options, Path(work))
                self.assertTrue(score(self.model, CASE, result, options).verified, result[:3])

    def test_paired_counters_keep_timeouts_and_reset_each_run(self):
        limited = SimpleNamespace(
            stdout="status\titerations\tsetup_seconds\tseconds\nTimeLimit\t39\t.012\t.489\n",
            stderr="456 instructions retired\n123 cycles elapsed\n45056 maximum resident set size",
            returncode=1,
        )
        args = ["compare_cblib", "--jkopt-pair", "a", "b", "--only", "qssp90",
                "--time-limit", ".5", "--counters"]
        output = io.StringIO()
        with (
            patch.dict(os.environ),
            patch("sys.argv", args),
            patch("sys.platform", "darwin"),
            patch("compare_cblib.load", return_value=self.model),
            patch("subprocess.run", side_effect=[limited, subprocess.TimeoutExpired("b", 30)]),
            redirect_stdout(output),
            redirect_stderr(io.StringIO()),
        ):
            main()
        first, second = csv.DictReader(output.getvalue().splitlines(), delimiter="\t")
        self.assertEqual((first["solver"], first["status"], first["verified"]),
                         ("before", "TimeLimit", "False"))
        keys = ("iterations", "setup", "solve", "instructions", "cycles", "rss")
        self.assertEqual([first[k] for k in keys], ["39", ".012", ".489", "456", "123", "45056"])
        self.assertEqual((second["status"], second["verified"]), ("Killed", "False"))
        self.assertFalse(any(second[k] for k in keys))

    def test_default_tsv_has_no_counter_fields(self):
        args = ["compare_cblib", "--jkopt-pair", "a", "b", "--only", "qssp90"]
        output = io.StringIO()
        with (
            patch.dict(os.environ),
            patch("sys.argv", args),
            patch("compare_cblib.load", return_value=self.model),
            patch("compare_cblib.run_jkopt", return_value=("Killed", False, float("inf"), None, None)),
            redirect_stdout(output),
            redirect_stderr(io.StringIO()),
        ):
            main()
        header = next(csv.reader(output.getvalue().splitlines(), delimiter="\t"))
        self.assertEqual(header, ["round", "solver", "name", "tolerance", "limit", *Score._fields])

    def test_counters_require_a_supported_process(self):
        for system, solver in (("linux", "jkopt"), ("darwin", "clarabel")):
            with (
                self.subTest(system=system, solver=solver),
                patch("sys.argv", ["compare_cblib", "--solvers", solver, "--counters"]),
                patch("sys.platform", system),
                redirect_stderr(io.StringIO()) as log,
                self.assertRaises(SystemExit),
            ):
                main()
            self.assertIn("--counters requires", log.getvalue())

    def test_flipped_duals_fail_the_shared_check(self):
        result = self.check("clarabel", flip=True)
        self.assertFalse(result.verified)
        self.assertGreater(max(result.dual, result.gap), OPTIONS.tolerance)


if __name__ == "__main__":
    unittest.main()
