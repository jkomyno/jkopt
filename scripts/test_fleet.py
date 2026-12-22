# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0"]
# ///
"""Exercise the fleet replay and paired MILP scorecard against archived rows."""

import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

import fleet
import report_miplib as report

RESULTS = Path(__file__).resolve().parents[1] / "benchmarks" / "results"


class PairedTest(unittest.TestCase):
    def test_returned_and_on_time_quality_have_different_support(self):
        rows = report.read(RESULTS / "choices-four.tsv")
        scores = report.paired_joint(rows)
        gurobi = scores["Gurobi-14.0.0"]
        self.assertEqual(gurobi.total(), 56)
        self.assertEqual(gurobi["loss", "loss"], 21)
        self.assertEqual(scores["SCIP-10.0"]["win", "loss"], 12)
        disputed = [r for r in rows if r["name"] == "supportcase26"]
        self.assertTrue(disputed)
        self.assertEqual(report.paired_joint(disputed), {})
        timely = report.paired_joint(filter(report.on_time, rows))
        self.assertEqual(timely["Gurobi-14.0.0"], {("tie", "tie"): 8})

    def test_maximization_missing_bound_and_late_optimum(self):
        ours = dict(name="x", sense="max", objective="10", bound="10", gap="0",
                    solver="jkopt", status="Optimal", solve_s="1.001", limit_s="1", check="")
        other = dict(ours, solver="peer", objective="9", bound="12", gap=".33", solve_s="1")
        self.assertFalse(report.on_time(ours))
        self.assertTrue(report.on_time(dict(ours, solve_s=0)))
        self.assertFalse(report.on_time(dict(ours, solve_s=None)))
        self.assertFalse(report.on_time(dict(ours, limit_s="")))
        self.assertTrue(report.on_time(other))
        self.assertEqual(report.paired_joint([ours, other]), {"peer": {("win", "win"): 1}})
        other["bound"] = ""
        self.assertEqual(report.paired_joint([ours, other]), {})
        self.assertEqual(report.paired_costs([ours, other]), {"jkopt vs peer": {"jkopt": 1}})


class FleetTest(unittest.TestCase):
    def test_shared_slots_span_two_independent_batteries(self):
        case = fleet.Fleet([fleet.Vehicle(2, 1, 1)] * 2, [fleet.Job(0, 3, 2, 2, None)] * 2)
        shared = case._replace(share_first_pair=True)
        self.assertEqual(fleet.exhaustive(case), 6)
        self.assertEqual(fleet.exhaustive(shared), float("inf"))
        with TemporaryDirectory() as directory:
            path = Path(directory) / "shared.mps"
            path.write_text(fleet.mps(shared))
            self.assertEqual(fleet.highs(path, 3, 1000).status, "Infeasible")

    def test_reference_without_presolve_recovers_shared_slot_optimum(self):
        case = fleet.generate(10244, 9, 45, 12)._replace(share_first_pair=True)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "shared.mps"
            path.write_text(fleet.mps(case))
            reference = fleet.highs(path, 30, 1000000, presolve="off")
        self.assertEqual(reference.status, "Optimal")
        self.assertEqual(fleet.audit(case, reference.point, reference.objective)[0], 721)
        self.assertAlmostEqual(reference.bound, 721)

    def test_legacy_replay(self):
        with redirect_stdout(io.StringIO()) as out:
            fleet.replay(RESULTS / "fleet-larger.jsonl", larger=True)
        for solver, count in (("jkopt", 5), ("highs", 17), ("scip", 24)):
            self.assertIn(f"{solver} on-time optimal {count} of 30", out.getvalue())

    def test_custom_roster_requires_matching_probe_budget(self):
        with (RESULTS / "fleet-larger.jsonl").open() as source:
            rows = [r for r in map(json.loads, source) if r["seed"] in (0, 1, 2, 2001)]
        with TemporaryDirectory() as directory:
            path = Path(directory) / "trial.jsonl"

            def replay():
                path.write_text("".join(json.dumps(r) + "\n" for r in rows))
                with redirect_stdout(io.StringIO()):
                    fleet.replay(path, larger=True, seeds=[2001], probe_nodes=32)

            with self.assertRaisesRegex(ValueError, "incomplete"):
                replay()
            probes = [dict(r, phase="probe", node_limit=32) for r in rows
                      if r["seed"] == 2001 and r["phase"] == "root"]
            rows.extend(probes)
            replay()
            probes[0]["node_limit"] = 33
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                replay()


if __name__ == "__main__":
    unittest.main()
