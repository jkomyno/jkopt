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
import verify_hsd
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
            "graph": 42,
            "graph-transfer": 36,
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

    def graph_prices(self, lp):
        """Recover the primitive signed row weights from the serialized columns."""
        self.assertTrue(all(v == -math.inf for v in lp.col_lower_))
        self.assertTrue(all(v == math.inf for v in lp.col_upper_))
        self.assertFalse(any(lp.col_cost_))
        matrix = lp.a_matrix_
        columns = [[] for _ in range(lp.num_col_)]
        starts, indices, values = matrix.start_, matrix.index_, matrix.value_
        for i in range(lp.num_row_):
            for k in range(starts[i], starts[i + 1]):
                columns[indices[k]].append((i, Fraction(values[k])))
        neighbors = [[] for _ in range(lp.num_row_)]
        for (i, a), (j, b) in columns:
            neighbors[i].append((j, -a / b))
            neighbors[j].append((i, -b / a))
        prices = {0: Fraction(1 if math.isfinite(lp.row_lower_[0]) else -1)}
        pending = [0]
        while pending:
            i = pending.pop()
            for j, ratio in neighbors[i]:
                price = prices[i] * ratio
                if j in prices:
                    self.assertEqual(prices[j], price)
                else:
                    prices[j] = price
                    pending.append(j)
        self.assertEqual(len(prices), lp.num_row_)
        scale = math.lcm(*(price.denominator for price in prices.values()))
        return [int(prices[i] * scale) for i in range(lp.num_row_)]

    def check_graph_twin(self, twin, prices, target, witness):
        self.assertEqual(self.graph_prices(twin), prices)
        lower, upper = twin.row_lower_, twin.row_upper_
        margin = sum(
            p * Fraction(lower[i] if p > 0 else upper[i]) for i, p in enumerate(prices)
        )
        self.assertEqual(margin, target)
        with self.assertRaisesRegex(ValueError, "no strict separation"):
            verify_hsd.check(twin, witness, False)

    def test_graph_proofs_fail_on_both_feasible_twins(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "graph.mps"
            witness = Path(work) / "witness"
            for panel in ("graph", "graph-transfer"):
                twins = {name: text for name, _, (text, _) in generated(panel)}
                for case in alternatives(panel):
                    name = case["name"]
                    with self.subTest(name=name):
                        path.write_text(case["text"])
                        lp = verify_hsd.read_lp(path, case["nnz"])
                        prices = self.graph_prices(lp)
                        self.assertEqual(min(map(abs, prices)), int(name.split("-")[2]))
                        witness.write_text(
                            "".join(f"y\t{i}\t{p}\n" for i, p in enumerate(prices))
                        )
                        kind, gap, passes = verify_hsd.check(lp, witness, False)
                        self.assertEqual((kind, passes), ("infeasible", 0))
                        self.assertIn(gap, map(abs, prices))
                        targets = (("boundary", 0), ("interior", -gap / 2**22))
                        for suffix, target in targets:
                            path.write_text(twins.pop(f"{name}-{suffix}"))
                            twin = verify_hsd.read_lp(path, case["nnz"])
                            self.check_graph_twin(twin, prices, target, witness)
                self.assertFalse(twins)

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
            "assorted": 60,
            "forest": 60,
            "prices": 528,
            "graph": 84,
            "graph-transfer": 72,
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

    def test_mixed_optima_by_rational_primal_and_dual_substitution(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "mixed.mps"
            for panel in ("assorted", "forest"):
                for name, _, (text, optimum) in generated(panel):
                    with self.subTest(name=name):
                        path.write_text(text)
                        solver = highspy.Highs()
                        solver.silent()
                        self.assertEqual(
                            solver.readModel(str(path)), highspy.HighsStatus.kOk
                        )
                        n, density = map(int, name.split("-")[2:4])
                        extra = density if panel == "forest" else n * density // 8
                        self.check_mixed_basis(solver.getLp(), n, extra, optimum)

    def check_mixed_basis(self, lp, n, extra, optimum):
        self.assertEqual((lp.num_row_, lp.num_col_), (n, n + extra))
        self.assertEqual(list(lp.row_lower_), list(lp.row_upper_))
        matrix = lp.a_matrix_
        self.assertEqual(matrix.format_, highspy.MatrixFormat.kColwise)
        starts, indices = matrix.start_, matrix.index_
        values = list(map(Fraction, matrix.value_))
        columns = [
            dict(zip(indices[a:b], values[a:b], strict=True))
            for a, b in zip(starts[:-1], starts[1:], strict=True)
        ]
        rhs = list(map(Fraction, lp.row_lower_))
        cost = list(map(Fraction, lp.col_cost_))
        lower, upper = lp.col_lower_, lp.col_upper_

        # Solve the first n columns for x with the other variables at zero.
        residual = rhs.copy()
        x = [0] * (n + extra)
        for j in range(n):
            column = columns[j]
            self.assertEqual(min(column), j)
            x[j] = residual[j] / column[j]
            for i, a in column.items():
                residual[i] -= a * x[j]
        self.assertEqual(residual, [0] * n)

        # Back substitution fixes y. Check every additional reduced cost
        # against its active bound, then compare the two exact objectives.
        y = [0] * n
        for j in reversed(range(n)):
            column = columns[j]
            tail = sum(a * y[i] for i, a in column.items() if i > j)
            y[j] = (cost[j] - tail) / column[j]
        for j, column in enumerate(columns):
            self.assertLessEqual(lower[j], x[j])
            self.assertLessEqual(x[j], upper[j])
            reduced = cost[j] - sum(a * y[i] for i, a in column.items())
            if j < n:
                self.assertEqual(reduced, 0)
            else:
                self.assertIn(len(column), (2, 5, 9))
                self.assertNotEqual(reduced, 0)
                self.assertEqual(lower[j] if reduced > 0 else upper[j], 0)
        self.assertEqual(sum(c * v for c, v in zip(cost, x, strict=True)), optimum)
        self.assertEqual(sum(b * v for b, v in zip(rhs, y, strict=True)), optimum)

    def test_planted_cost(self):
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "control.mps"
            for panel in (
                "triangular",
                "flow",
                "assorted",
                "forest",
                *hsd_alternatives.FEASIBLE,
            ):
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
