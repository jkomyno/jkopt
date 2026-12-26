# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Cross-check the planted LP optima with an independent solver."""

import tempfile
import unittest
from pathlib import Path

import highspy
import hsd_alternatives
from replay_hsd_controls import generated
from replay_infeas import generated as alternatives


class GeneratedControls(unittest.TestCase):
    def test_alternatives(self):
        counts = {
            "wide": 32,
            "balanced": 6,
            "zero": 24,
            "boxed": 24,
            "over": 36,
            "large": 12,
        }
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "alternative.mps"
            for panel in hsd_alternatives.PANELS:
                cases = list(alternatives(panel))
                self.assertEqual(len({case["name"] for case in cases}), counts[panel])
                for case in cases:
                    with self.subTest(case=case["name"]):
                        source.write_text(case["text"])
                        solver = highspy.Highs()
                        solver.silent()
                        solver.setOptionValue("threads", 1)
                        self.assertEqual(
                            solver.readModel(str(source)), highspy.HighsStatus.kOk
                        )
                        self.assertEqual(solver.getNumCol(), case["n_vars"])
                        self.assertEqual(solver.getNumRow(), case["n_cons"])
                        self.assertEqual(solver.getNumNz(), case["nnz"])
                        self.assertEqual(solver.run(), highspy.HighsStatus.kOk)
                        expected = (
                            highspy.HighsModelStatus.kUnbounded
                            if panel == "wide"
                            else highspy.HighsModelStatus.kInfeasible
                        )
                        self.assertEqual(solver.getModelStatus(), expected)

    def test_panel_sizes_and_paired_order(self):
        names = set()
        for panel in ("triangular", "flow"):
            trials = list(generated(panel))
            self.assertEqual(len(trials), 24)
            self.assertEqual(sum(parity % 2 for _, parity, _ in trials), 12)
            names.update(name for name, _, _ in trials)
        self.assertEqual(len(names), 48)

    def test_planted_cost(self):
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "control.mps"
            for panel in ("triangular", "flow", *hsd_alternatives.FEASIBLE):
                for name, _, (text, optimum) in generated(panel):
                    with self.subTest(name=name):
                        source.write_text(text)
                        solver = highspy.Highs()
                        solver.silent()
                        solver.setOptionValue("threads", 1)
                        self.assertEqual(
                            solver.readModel(str(source)), highspy.HighsStatus.kOk
                        )
                        self.assertEqual(solver.run(), highspy.HighsStatus.kOk)
                        self.assertEqual(
                            solver.getModelStatus(), highspy.HighsModelStatus.kOptimal
                        )
                        self.assertAlmostEqual(
                            solver.getObjectiveValue(), optimum, places=10
                        )


if __name__ == "__main__":
    unittest.main()
