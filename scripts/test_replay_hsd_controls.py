# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Cross-check the planted LP optima with an independent solver."""

import math
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import highspy
import hsd_alternatives
from replay_hsd_controls import generated, point_digest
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

    def test_only_elapsed_time_is_excluded_from_coordinate_comparison(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "lp.point"
            self.assertEqual(point_digest(path), (None, None))
            path.write_bytes(b"0.10\n")
            self.assertEqual(point_digest(path), (None, None))
            path.write_bytes(b"0.10\nx\t2\ny\t3\n")
            expected = point_digest(path)
            self.assertEqual(expected[0], 2)
            path.write_bytes(b"0.14\nx\t2\ny\t3\n")
            self.assertEqual(point_digest(path), expected)
            for change in (b"x\t2\ny\t4\n", b"a\t2\ny\t3\n", b"y\t3\nx\t2\n"):
                path.write_bytes(b"0.10\n" + change)
                self.assertNotEqual(point_digest(path), expected)

    def test_panel_sizes_and_paired_order(self):
        names = set()
        counts = {
            "triangular": 24,
            "flow": 24,
            "sparse": 48,
            "transfer": 48,
            "prices": 528,
        }
        for panel, count in counts.items():
            trials = list(generated(panel))
            self.assertEqual(len(trials), count)
            self.assertEqual(sum(parity % 2 for _, parity, _ in trials), count // 2)
            names.update(name for name, _, _ in trials)
        self.assertEqual(len(names), sum(counts.values()))

    def test_difference_optima_by_rational_forward_substitution(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "differences.mps"
            for panel in ("sparse", "transfer", "prices"):
                for name, _, (text, optimum) in generated(panel):
                    with self.subTest(name=name):
                        path.write_text(text)
                        solver = highspy.Highs()
                        solver.silent()
                        self.assertEqual(
                            solver.readModel(str(path)), highspy.HighsStatus.kOk
                        )
                        lp = solver.getLp()
                        n, stride = map(int, name.split("-")[1:3])
                        self.assertEqual((lp.num_row_, lp.num_col_), (n, n))
                        matrix = lp.a_matrix_
                        self.assertEqual(matrix.format_, highspy.MatrixFormat.kColwise)
                        rhs = list(map(Fraction, lp.row_lower_))
                        self.assertEqual(rhs, list(map(Fraction, lp.row_upper_)))
                        value = terms = 0
                        for j in range(n):
                            start, end = matrix.start_[j : j + 2]
                            column = dict(
                                zip(
                                    matrix.index_[start:end],
                                    matrix.value_[start:end],
                                    strict=True,
                                )
                            )
                            self.assertEqual(
                                set(column), {j, j + 1} if j + 1 < n else {j}
                            )
                            x = rhs[j] / Fraction(column[j])
                            lo, hi, cost = (
                                lp.col_lower_[j],
                                lp.col_upper_[j],
                                lp.col_cost_[j],
                            )
                            self.assertLessEqual(lo, x)
                            self.assertLessEqual(x, hi)
                            value += Fraction(cost) * x
                            if j + 1 < n:
                                rhs[j + 1] -= Fraction(column[j + 1]) * x
                            terms += any(
                                t != 0 and math.isfinite(t) for t in (lo, hi, cost)
                            )
                        self.assertEqual(value, Fraction(optimum))
                        self.assertEqual(terms, n // stride)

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
