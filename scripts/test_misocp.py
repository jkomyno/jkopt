# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "numpy==2.5.5", "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Regression checks for the mixed-integer cone benchmark and checker."""

import csv
import io
import tempfile
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import bench_binary
import cbf
import check_quadratic_shipping as shipping
import check_service_assignment as service
import compare_cblib as continuous
import compare_misocp as mixed
import numpy as np

# Maximize x + 7, with x integral, (t, u, x) in QR, t <= 1, u = 1.
# Relaxing integrality gives sqrt(2) + 7.
CBF = """VER
3
OBJSENSE
MAX
VAR
3 1
QR 3
INT
1
2
CON
2 2
L- 1
L= 1
OBJACOORD
1
2 1
OBJBCOORD
7
ACOORD
2
0 0 1
1 1 1
BCOORD
2
0 -1
1 -1
"""
OPTIONS = SimpleNamespace(time_limit=5, node_limit=1000, tolerance=1e-6,
                          precision="f64", device="cpu")


class Misocp(unittest.TestCase):
    def setUp(self):
        raw, self.integers = cbf.read_mixed(CBF)
        self.model = continuous.model(raw)

    def test_explicit_mixed_reader(self):
        with self.assertRaises(cbf.Unsupported):
            cbf.read(CBF)
        self.assertEqual(self.integers, [2])
        for invalid in ("-1", "1\n3", "1\n-1", "2\n2\n2"):
            with self.subTest(invalid), self.assertRaises(ValueError):
                cbf.read_mixed(CBF.replace("INT\n1\n2", f"INT\n{invalid}"))

    def test_column_orders_preserve_cone_axes_and_original_coordinates(self):
        data = CBF.replace("3 1\nQR 3", "7 3\nQR 3\nF 2\nL+ 2")
        raw, _ = cbf.read_mixed(data)
        original = continuous.model(raw)
        integers = [2, 4, 6]
        x = np.array([1., 1., 1., -2.5, 0., 0.25, 2.])
        for order in ["reverse", "317601", "317602"]:
            model, ids, inverse = mixed.permute_columns(original, integers, order)
            self.assertEqual(ids, sorted(inverse[integers]))
            self.assertEqual(list(inverse[:3]), list(range(inverse[0], inverse[0] + 3)))
            moved = x[np.argsort(inverse)]
            np.testing.assert_array_equal(moved[inverse], x)
            np.testing.assert_array_equal(model.a @ moved, original.a @ x)
            self.assertEqual(model.c @ moved, original.c @ x)
            for kind, block in continuous.blocks(model.var_cones):
                self.assertEqual(continuous.distance(kind, moved[block]), 0.)
            self.assertEqual(model.var_cones.count(("QR", 3)), 1)

    def test_check(self):
        result = mixed.Result("Optimal", 1, 0.1, -1, -1, 0, np.array([1., 1., 1.]))

        def check(**changes):
            return mixed.score(self.model, self.integers, result._replace(**changes), 8, OPTIONS)

        self.assertTrue(check().accepted)
        self.assertEqual(check().objective, 8)
        self.assertFalse(check(x=np.array([1, 1, 0.5])).feasible)
        self.assertFalse(check(x=np.array([-1, -1, 1])).feasible)
        self.assertFalse(check(x=np.array([0, 1, 1])).feasible)
        self.assertFalse(check(x=np.array([1, 1, np.nan])).accepted)
        self.assertFalse(check(x=None).accepted)
        self.assertFalse(check(bound=-2).accepted)
        self.assertFalse(check(objective=1).accepted)
        self.assertFalse(check(seconds=6).accepted)
        self.assertFalse(check(status="TimeLimit").accepted)
        self.assertFalse(mixed.score(self.model, self.integers, result, 9, OPTIONS).accepted)

    def test_scip(self):
        result = mixed.scip(self.model, self.integers, OPTIONS)
        self.assertTrue(mixed.score(self.model, self.integers, result, 8, OPTIONS).accepted)

    def test_jkopt(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            binary = bench_binary.build(directory, "misocp")
            for method in ("auto", "oa", "separated"):
                with self.subTest(method):
                    result = mixed.jkopt(binary, self.model, self.integers, method, OPTIONS, directory)
                    checked = mixed.score(self.model, self.integers, result, 8, OPTIONS)
                    self.assertTrue(checked.accepted, (result, checked))

    def test_paired_runs_alternate_and_check_both_answers(self):
        case = {"name": "single", "copt_objective": "8"}
        output = io.StringIO()
        calls = []

        def worker(exe, *args, **kwargs):
            calls.append(exe.name)
            x = np.array([1., 1., 1. if exe.name == "new" else 0.5])
            return mixed.Result("Optimal", 1, 0.1, -1, -1, 0, x)

        with (
            patch("sys.argv", ["compare", "--jkopt-pair", "old", "new", "--rounds", "2"]),
            patch.object(mixed, "cases", return_value=[case]),
            patch.object(mixed, "load", return_value=(self.model, self.integers)),
            patch.object(mixed, "jkopt", side_effect=worker),
            redirect_stdout(output),
        ):
            mixed.main()
        rows = list(csv.DictReader(output.getvalue().splitlines(), delimiter="\t"))
        self.assertEqual(calls, ["old", "new", "new", "old"])
        self.assertEqual([r["build"] for r in rows], ["before", "after", "after", "before"])
        self.assertEqual([r["accepted"] for r in rows], ["False", "True", "True", "False"])

    def test_manifest(self):
        rows = mixed.cases()
        self.assertEqual(len(rows), 47)
        self.assertEqual(len({row["name"] for row in rows}), 47)
        self.assertEqual(len({row["sha256"] for row in rows}), 47)
        self.assertEqual(sum(bool(row["mosek_root"]) for row in rows), 10)

    def test_shipping_intervals_contain_exact_optima(self):
        for n in range(2, 8):
            fees = [shipping.UNIT * (i + 1) // 4 for i in range(n)]
            weights = [[Fraction(shipping.UNIT, 1 + (7*i + 3*j) % 17)
                        for j in range(4)] for i in range(n)]
            lo, hi, _ = shipping.enclose(fees, weights)
            values = []
            for mask in range(1, 1 << n):
                sites = [i for i in range(n) if mask & (1 << i)]
                cost = sum(fees[i] for i in sites)
                for j in range(4):
                    cost += shipping.UNIT**2 / sum(weights[i][j] for i in sites)
                values.append(cost)
            self.assertLessEqual(lo, min(values))
            self.assertGreaterEqual(hi, min(values))
            self.assertLess(hi - lo, 10000)

    def test_service_intervals_include_enumerated_optima(self):
        for n in range(2, 8):
            weights = [3 + i % 4 for i in range(n)]
            rates = [12, 14, 17]
            fees = [23, 45, 37]
            delays = [83, 91, 73]
            costs = [[5 + (i*7+s*11) % 17 for i in range(n)] for s in range(3)]
            values = []
            for choices in product(range(3), repeat=n):
                loads = [sum(w for w, j in zip(weights, choices) if j == s) for s in range(3)]
                if all(w < r for w, r in zip(loads, rates)):
                    direct = sum(costs[s][i] for i, s in enumerate(choices))
                    values.append(direct + sum(f + Fraction(d*w, r-w)
                                               for w, r, f, d in zip(loads, rates, fees, delays) if w))
            lo, hi = service.enclose(weights, rates, fees, delays, costs)
            self.assertLessEqual(lo, min(values))
            self.assertGreaterEqual(hi, min(values))
            self.assertEqual(hi - lo, len(rates))

    def test_bad_archive_is_not_cached(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(mixed, "CACHE", Path(tmp)), \
                patch.object(mixed.fetch_cblib, "get", return_value=b"wrong"):
            with self.assertRaisesRegex(ValueError, "pinned archive"):
                mixed.load(mixed.cases()[0])
            self.assertEqual(list(Path(tmp).iterdir()), [])


if __name__ == "__main__":
    unittest.main()
