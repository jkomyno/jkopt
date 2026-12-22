# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "highspy==1.16.1", "numpy==2.5.5", "ortools==10.0.0rc1",
#     "osqp==1.1.3", "scipy==1.18.1",
# ]
# ///
"""Exercise MILP evidence at the adapter and the worker boundary."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import solve


MODEL = """NAME tiny
ROWS
 N cost
 G floor
COLUMNS
 M1 'MARKER' 'INTORG'
 x cost 1 floor 1
 M2 'MARKER' 'INTEND'
RHS
 RHS floor 1
BOUNDS
 UP BND x 2
ENDATA
"""


class MilpEvidenceTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.path = self.tmp / "tiny.mps"
        self.path.write_text(MODEL)
        self.point = self.tmp / "trace.point"
        self.case = dict(kind="milp", status="opt", objective="1", name="tiny")
        self.args = SimpleNamespace(solver="jkopt", variant="cpu-f64", limit=1, tolerance=1e-6,
                                    suite="lots", instance="tiny",
                                    options=dict(device="cpu", precision="f64", threads=1))

    def measure(self, status, **fields):
        self.case["sha256"] = hashlib.sha256(self.path.read_bytes()).hexdigest()
        with patch.object(solve, "version", return_value="test"), patch.dict(solve.SOLVERS[self.args.solver].adapters,
                        milp=lambda job: dict(status=status, seconds=0.1, **fields)):
            return solve.measure(self.args, self.case, self.path, self.tmp)

    def test_lp_marker_and_reference_are_independent(self):
        job = SimpleNamespace(suite="miplib-infeas", point=self.point, path=self.path,
                              case={"status": "unbounded", "name": "tiny"})
        row = {"status": "Infeasible"}
        for marker in ("", "unbounded"):
            self.point.write_text(marker)
            ok, claim = solve.checked(job, row, "infeasible")
            self.assertFalse(ok)
            self.assertNotIn("lp_proof", claim)
        self.point.write_text("infeasible")
        ok, claim = solve.checked(job, row, "infeasible")
        self.assertFalse(ok)
        self.assertEqual(claim["lp_proof"], "binary64")
        job.case["name"] = "atlanta-ip_ub"
        with self.assertRaisesRegex(ValueError, "pinned"):
            solve.checked(job, row, "infeasible")
        job.case["status"] = "infeasible"
        self.assertTrue(solve.checked(job, row, "infeasible")[0])

    def test_unknown_infeasible_is_unsupported(self):
        self.case.update(status="unkn", objective="")
        row = self.measure("Infeasible")
        self.assertFalse(row["checked"])
        self.assertIn("unsupported", row["error"])

    def test_comparison_gap(self):
        self.point.write_text("x\t1\n")
        row = self.measure("Optimal", objective=1, bound=0.9999995)
        self.assertTrue(row["checked"], row["error"])
        self.assertAlmostEqual(row["gap"], 5e-7)
        self.assertTrue(row["milp"]["reference_agrees"])

    def test_numerical_completion_without_reference_agreement(self):
        self.path.write_text(MODEL.replace("x cost 1 ", "x cost 1.0000005 "))
        self.point.write_text("x\t1\n")
        row = self.measure("Optimal", objective=1.0000005, bound=1)
        self.assertTrue(row["checked"], row["error"])
        self.assertFalse(row["milp"]["reference_agrees"])
        self.assertFalse(row["milp"]["proof_verified"])

    def test_reference_is_not_a_proof(self):
        self.assertIn("reference is feasible", self.measure("Infeasible")["error"])
        self.case.update(status="inf", objective="")
        row = self.measure("Infeasible")
        self.assertTrue(row["checked"])
        self.assertTrue(row["milp"]["reference_agrees"])
        self.assertFalse(row["milp"]["proof_verified"])
        self.point.write_text("x\t1\n")
        self.assertIn("with a solution", self.measure("Infeasible", objective=1)["error"])

    def test_maximum_and_best_known(self):
        self.path.write_text(MODEL.replace("ROWS", "OBJSENSE\n MAX\nROWS"))
        self.point.write_text("x\t2\n")
        self.case.update(status="best", objective="1")
        row = self.measure("Optimal", objective=2, bound=2.000001)
        self.assertTrue(row["checked"], row["error"])
        self.assertAlmostEqual(row["gap"], 5e-7)
        self.assertEqual(row["milp"]["sense"], "max")
        self.assertFalse(row["milp"]["reference_agrees"])
        self.assertIsNone(row["ref_error"])
        self.assertIn("crosses", self.measure("Optimal", objective=2, bound=1.999999)["error"])

    def test_timeout_preserves_evidence(self):
        row = self.measure("TimeLimit", bound=0.5)
        self.assertTrue(row["milp"]["bound_consistent"])
        self.assertFalse(row["milp"]["point_checked"])
        self.assertIsNone(row["gap"])
        self.point.write_text("x\t2\n")
        row = self.measure("TimeLimit", objective=2, bound=0, first_incumbent_ms=0)
        self.assertFalse(row["checked"])
        self.assertTrue(row["milp"]["point_checked"])
        self.assertEqual(row["gap"], 1)
        self.assertEqual(row["first_incumbent_ms"], 0)
        row = self.measure("TimeLimit", objective=2, bound=1.5, first_incumbent_ms=10)
        self.assertTrue(row["milp"]["point_checked"])
        self.assertEqual(row["first_incumbent_ms"], 10)
        self.assertFalse(row["milp"]["bound_consistent"])
        self.assertIn("excludes", row["error"])
        self.point.write_text("x\t1.5\n")
        self.assertFalse(self.measure("TimeLimit", objective=1.5)["milp"]["point_checked"])

    def test_invalid_or_missing_first_times(self):
        row = self.measure("TimeLimit", first_incumbent_ms=0)
        self.assertIn("invalid first", row["error"])
        self.point.write_text("x\t1\n")
        for ms in (-1, 101):
            row = self.measure("Optimal", objective=1, bound=1, first_incumbent_ms=ms)
            self.assertFalse(row["checked"])
            self.assertIsNone(row["first_incumbent_ms"])
        self.assertIsNone(self.measure("Optimal", objective=1, bound=1)["first_incumbent_ms"])

    def test_trace_first_time_and_legacy_rows(self):
        limits = SimpleNamespace(limit=1, wall=None)
        with patch.object(solve.ts.subprocess, "Popen") as start:
            proc = start.return_value.__enter__.return_value
            proc.returncode = 0
            for suffix, expected in (("", None), ("\t-", None), ("\t0", 0), ("\t3210000", 3.21)):
                proc.communicate.return_value = ("0\t10000000\tOptimal\t0\t0\t1\t1\tTree" + suffix, "")
                row = solve.ts.native("trace", self.case, self.path, self.tmp, limits, 1e-6, 0)
                self.assertEqual(row.get("first_incumbent_ms"), expected)

    def test_peer_receives_requested_gap(self):
        job = SimpleNamespace(path=self.path, point=self.point, limit=1, tol=1e-6)
        with patch.object(solve.mip, "solve", return_value={"status": "gaplimit"}) as run:
            row = solve.mip_worker("scip")(job)
            self.assertEqual(run.call_args.args[0][-2:], ["--gap", "1e-06"])
            self.assertEqual(solve.normalize("scip", row), ("gaplimit", "optimal"))
        self.point.write_text("x\t1\n")
        self.assertTrue(solve.checked(job=SimpleNamespace(**vars(job), family="milp", case=self.case,
                                                         suite="lots"),
                                      row=dict(row, objective=1, bound=1), status="optimal")[0])


if __name__ == "__main__":
    unittest.main()
