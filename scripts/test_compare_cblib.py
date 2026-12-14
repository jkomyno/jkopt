"""Check the CBF reader and every solver's dual mapping against the shared conic check."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import bench_binary
import cbf
from compare_cblib import ADAPTERS, model, run_jkopt, score, solve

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
            result = run_jkopt(bench_binary.build(directory, "cblib"), self.model, OPTIONS, directory)
        self.assertTrue(score(self.model, CASE, result, OPTIONS).verified, result[:3])

    def test_flipped_duals_fail_the_shared_check(self):
        result = self.check("clarabel", flip=True)
        self.assertFalse(result.verified)
        self.assertGreater(max(result.dual, result.gap), OPTIONS.tolerance)


if __name__ == "__main__":
    unittest.main()
