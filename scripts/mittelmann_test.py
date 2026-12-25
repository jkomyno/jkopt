# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["certifi==2026.11.20", "highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Offline tests for the Mittelmann panel and independent checks."""

import tempfile
import unittest
from pathlib import Path

import highspy
import mittelmann as m
import numpy as np


class Mittelmann(unittest.TestCase):
    def test_pinned_smoke(self):
        for suite, smoke in m.SMOKE.items():
            cases = [c for c, _ in m.cases(suite)]
            names = {c["name"] for c in cases}
            self.assertEqual(len(names), len(cases))
            self.assertTrue(set(smoke) <= names)
            for case in cases:
                self.assertRegex(case["sha256"], r"^[0-9a-f]{64}$")
        self.assertEqual(len(list(m.cases("qp"))), 138)

    def test_late_or_unverified_answers(self):
        row = {"status": "Optimal", "solve_ms": 1000, "limit_s": 1, "checked": True}
        self.assertTrue(m.accepted(row))
        infeasible = row | {"suite": "milp", "status": "Infeasible"}
        self.assertTrue(m.accepted(infeasible))
        self.assertFalse(m.accepted(infeasible | {"checked": False}))
        for change in (
            {"solve_ms": 1001},
            {"solve_ms": float("nan")},
            {"status": "TimeLimit"},
            {"error": "bad point"},
            {"checked": False},
        ):
            self.assertFalse(m.accepted(row | change))

    def test_basis_must_match_point(self):
        h = highspy.Highs()
        h.silent()
        h.addCol(-1, 0, 10, 0, [], [])
        h.addRow(-np.inf, 3, 1, [0], [1.0])
        h.ensureRowwise()
        basis = highspy.HighsBasis()
        b = highspy.HighsBasisStatus
        basis.col_status, basis.row_status = [b.kBasic], [b.kUpper]
        self.assertTrue(m.basis_ok(h, h.getLp(), [3.0], basis, 1e-6))
        self.assertFalse(m.basis_ok(h, h.getLp(), [2.0], basis, 1e-6))
        basis.row_status = [b.kBasic]
        self.assertFalse(m.basis_ok(h, h.getLp(), [3.0], basis, 1e-6))

    def test_nlp_gradients(self):
        rng = np.random.default_rng(42)
        for model, n in [(m.bearing, 160000), (m.electrons, 1200)]:
            x, v = rng.normal(size=(2, n))
            h = 1e-6
            derivative = (model(x + h * v)[0] - model(x - h * v)[0]) / (2 * h)
            np.testing.assert_allclose(derivative, model(x)[1] @ v, rtol=1e-6)

    def test_invalid_export(self):
        x = np.zeros(160000)
        cost, _ = m.bearing(x)
        with tempfile.TemporaryDirectory() as tmp:
            point = Path(tmp) / "point"
            np.r_[x, x].astype("<f8").tofile(point)
            with self.assertRaisesRegex(ValueError, "gradient mismatch"):
                m.check_nlp("bearing_400", point, cost, 1e-6)


if __name__ == "__main__":
    unittest.main()
