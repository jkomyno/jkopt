"""Check the CBF reader and every solver's dual mapping against the shared conic check."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import bench_binary
import cbf
import trace_cases
from compare_cblib import ADAPTERS, check, model, run_jkopt, score, solve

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

    def check(self, name, flip=False):
        status, ok, seconds, x, y = solve(name, self.model, 1e-9, 10.0)
        return score(self.model, CASE, (status, ok, seconds, x, -y if flip else y), OPTIONS)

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

    def test_flipped_duals_fail_the_shared_check(self):
        result = self.check("clarabel", flip=True)
        self.assertFalse(result.verified)
        self.assertGreater(max(result.dual, result.gap), OPTIONS.tolerance)


if __name__ == "__main__":
    unittest.main()
