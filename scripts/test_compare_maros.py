"""Check the Maros reader and every solver's dual mapping against the shared KKT check."""

import io
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from compare_maros import SOLVERS, main, problem, score, solve
from verify_maros import load

# min x1^2/2 + x2^2/2 + x3^2/2 - 3 x1 + x2 - 2 x3 + 5 x4 with x4 fixed at 0.5,
# one equality, one row of each inequality sense and a ranged row.
QPS = b"""NAME          SIGNS
ROWS
 N  COST
 E  EQ
 L  LE
 G  GE
 G  RANGE
 L  TINY
COLUMNS
    X1        COST      -3.0           EQ        1.0
    X1        LE        1.0            RANGE     1.0
    X1        TINY      1e-20
    X2        COST      1.0            EQ        1.0
    X2        LE        -1.0           GE        1.0
    X2        TINY      1e-9
    X3        COST      -2.0           EQ        1.0
    X3        GE        1.0            RANGE     1.0
    X4        COST      5.0            EQ        1.0
RHS
    RHS       EQ        2.5            LE        0.25
    RHS       GE        1.5            TINY      1.0
RANGES
    RNG       RANGE     1.0
BOUNDS
 UP BND       X2        3.0
 FR BND       X3
 FX BND       X4        0.5
QUADOBJ
    X1        X1        1.0
    X2        X2        1.0
    X3        X3        1.0
ENDATA
"""
OPTIONS = SimpleNamespace(tolerance=1e-6, time_limit=10.0)


class MarosTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.solver, self.lp = load(QPS, Path(self.directory.name) / "case.mps", (5, 4, 12))
        self.hessian = self.solver.getModel().hessian_

    def tearDown(self):
        self.directory.cleanup()

    def test_reader_keeps_entries_highs_drops(self):
        a = self.lp.a_matrix_
        tiny = self.lp.row_names_.index("TINY")
        self.assertEqual(a.value_[a.start_[tiny]:a.start_[tiny + 1]], [1e-20, 1e-9])

    def test_two_frozen_builds_alternate_without_rebuilding(self):
        argv = ["compare", "--only", "aug2d", "--solvers", "jkopt", "--rounds", "2",
                "--baseline", "old", "--candidate", "new"]
        with (
            patch("sys.argv", argv),
            patch("sys.stdout", new_callable=io.StringIO),
            patch("sys.stderr", new_callable=io.StringIO),
            patch("compare_maros.bench_binary.build") as build,
            patch("compare_maros.read", return_value=(self.solver, self.lp)),
            patch("compare_maros.run_jkopt", return_value=("TimeLimit", False, 10, None, None)) as run,
        ):
            main()
        build.assert_not_called()
        self.assertEqual([call.args[0] for call in run.call_args_list],
                         [Path(n).resolve() for n in ("old", "new", "new", "old")])

    def check(self, name, flip=False):
        status, ok, seconds, x, y = solve(name, problem(self.lp, self.hessian), 1e-8, 0.0, 10.0)
        return score(self.lp, self.hessian, {"objective": "0"},
                     (status, ok, seconds, x, -y if flip else y), OPTIONS)

    def test_every_solver_point_passes_the_shared_check(self):
        for name in SOLVERS[1:]:
            with self.subTest(name=name):
                self.assertTrue(self.check(name).verified)

    @unittest.skipUnless(os.getenv("TEST_GUROBI"), "requires a Gurobi license")
    def test_gurobi_range_duals(self):
        self.assertTrue(self.check("gurobi").verified)
        self.assertFalse(self.check("gurobi", flip=True).verified)

    def test_flipped_duals_fail_the_shared_check(self):
        result = self.check("clarabel", flip=True)
        self.assertFalse(result.verified)
        self.assertGreater(max(result.dual, result.gap), OPTIONS.tolerance)


if __name__ == "__main__":
    unittest.main()
