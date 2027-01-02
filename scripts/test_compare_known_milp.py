# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import csv
import io
import unittest
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from compare_known_milp import run_panel, seeded_panel


class KnownOptimum(unittest.TestCase):
    def assert_highs_optimum(self, text, expected, *, places=7):
        """Check the generated file with a second solver at zero relative gap."""
        import highspy

        with TemporaryDirectory() as work:
            path = Path(work) / "instance.mps"
            path.write_text(text)
            solver = highspy.Highs()
            solver.silent()
            solver.setOptionValue("threads", 1)
            solver.setOptionValue("mip_rel_gap", 0.0)
            solver.setOptionValue("mip_feasibility_tolerance", 1e-9)
            solver.setOptionValue("primal_feasibility_tolerance", 1e-9)
            solver.setOptionValue("dual_feasibility_tolerance", 1e-9)
            self.assertEqual(solver.readModel(str(path)), highspy.HighsStatus.kOk)
            solver.run()
            if expected is None:
                self.assertEqual(solver.getModelStatus(), highspy.HighsModelStatus.kInfeasible)
                return
            self.assertEqual(solver.getModelStatus(), highspy.HighsModelStatus.kOptimal)
            self.assertAlmostEqual(solver.getObjectiveValue(), float(expected), places=places)


class KnownPanel(unittest.TestCase):
    def test_seeded_panel_prices_each_model_once_on_demand(self):
        log = []

        def generate(seed, suite):
            log.append((seed, suite))
            return seed + 1

        panel = seeded_panel(generate, lambda x: Fraction(x, 3))
        cases = panel("small", 6, 2)
        self.assertEqual(next(cases), (6, 7, Fraction(7, 3)))
        self.assertEqual(log, [(6, "small")])
        self.assertEqual(list(cases), [(7, 8, Fraction(8, 3))])
        self.assertEqual(log, [(6, "small"), (7, "small")])

    def test_empty_reference_requires_a_timely_proof_and_no_point(self):
        from compare_miplib import solve_checked

        for status, elapsed, accepted, error in [
            ("Infeasible", 1, 1, False),
            ("Infeasible", 1.01, 0, False),
            ("NodeLimit", 0.1, 0, False),
            ("Optimal", 0.1, 0, True),
            ("NumericalError", 0.1, 0, True),
        ]:
            run = {"status": status, "solve_s": elapsed}
            with patch("compare_miplib.run_local", return_value=run):
                result = solve_checked("solver", None, {"status": "inf"}, 1, None)
                self.assertEqual(result["accepted"], accepted)
                self.assertEqual(bool(result["check"]), error)
                self.assertEqual(result["verified"], 0)

        invalid = {"status": "Infeasible", "objective": "2", "solve_s": 0.1}
        with (
            patch("compare_miplib.run_local", return_value=invalid),
            patch("compare_miplib.verify", side_effect=lambda *a, **k: print("0")),
        ):
            result = solve_checked("solver", None, {"status": "inf"}, 1, None)
            self.assertEqual(result["accepted"], 0)
            self.assertIn("infeasible status with a solution", result["check"])

    def run_models(self, check, capture=False, price=Fraction(2, 3)):
        def cases(suite, seed, count):
            yield seed, 7, price

        def mps(case, order=None):
            return f"{case}:{order}"

        def worker(binary, path, reference, nodes, point, *, counters=False):
            self.assertEqual(counters, capture)
            self.assertEqual(reference["original"], "7:None")
            self.assertEqual(reference["status"], "inf" if price is None else "opt")
            if price is not None:
                from report_miplib import slack

                self.assertEqual(float(reference["objective"]), float(price))
                self.assertLessEqual(slack(reference["objective"]), max(1.0, abs(price)) * 1e-8)
            self.assertEqual(path.read_text(), "7:13")
            self.assertFalse(point.exists())
            point.write_text(binary.name)
            return {"status": "NodeLimit", "check": check, "instructions": 30, "cycles": 10}

        options = SimpleNamespace(
            binaries=[Path("a"), Path("b")],
            suite="test",
            seed=1,
            count=1,
            nodes=[1, 1],
            orders=["13"],
            rounds=2,
        )
        self.output = io.StringIO()
        with (
            patch("compare_miplib.solve_checked", worker),
            redirect_stdout(self.output),
        ):
            run_panel(options, cases, mps, lambda case: {"jobs": case}, counters=capture)

    def test_printed_references_retain_precision_and_empty_slices(self):
        for price in [Fraction(3, 2), 0, None]:
            self.run_models("", price=price)

    def test_orders_positions_and_fresh_paths(self):
        self.run_models("")
        rows = list(csv.DictReader(self.output.getvalue().splitlines(), delimiter="\t"))
        self.assertNotIn("instructions", rows[0])
        self.assertEqual([r["build"] for r in rows], list("10011001"))
        self.assertEqual([r["position"] for r in rows], list("12121212"))
        self.assertTrue(all(r["exact"] == "2/3" and r["jobs"] == "7" for r in rows))
        self.assertTrue(all(r["bound"] == r["check"] == "-" for r in rows))

    def test_requested_process_counters_follow_each_build(self):
        self.run_models("", capture=True)
        rows = list(csv.DictReader(self.output.getvalue().splitlines(), delimiter="\t"))
        self.assertEqual(len(rows), 8)
        self.assertTrue(all((r["instructions"], r["cycles"]) == ("30", "10") for r in rows))

    def test_report_every_failure_before_exit(self):
        with self.assertRaisesRegex(SystemExit, "8 failed claims"):
            self.run_models("bad bound")
        self.assertEqual(self.output.getvalue().count("bad bound"), 8)


if __name__ == "__main__":
    unittest.main()
