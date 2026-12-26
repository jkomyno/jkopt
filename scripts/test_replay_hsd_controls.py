# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Cross-check the planted LP optima with an independent solver."""

from pathlib import Path
import tempfile
import unittest

import highspy

from replay_hsd_controls import generated


class GeneratedControls(unittest.TestCase):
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
            for panel in ("triangular", "flow"):
                for name, _, (text, optimum) in generated(panel):
                    with self.subTest(name=name):
                        source.write_text(text)
                        solver = highspy.Highs()
                        solver.silent()
                        solver.setOptionValue("threads", 1)
                        self.assertEqual(solver.readModel(str(source)), highspy.HighsStatus.kOk)
                        self.assertEqual(solver.run(), highspy.HighsStatus.kOk)
                        self.assertEqual(solver.getModelStatus(), highspy.HighsModelStatus.kOptimal)
                        self.assertAlmostEqual(solver.getObjectiveValue(), optimum, places=10)


if __name__ == "__main__":
    unittest.main()
