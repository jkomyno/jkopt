"""Independent checks for binary selections coupled to large continuous slacks."""

import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import check_milp_forms as forms
import check_slack_steps as data
from test_compare_known_milp import KnownOptimum


class SlackSteps(KnownOptimum):
    def test_exact_witnesses_and_enumerated_bounds(self):
        for panel in data.PANELS:
            for seed in range(763819, 763824):
                group = list(forms.generated(seed, 1, panel))
                self.assertEqual(len(group), len(data.SHAPES))
                for suite, (case, _) in zip(data.suites(panel), group, strict=True):
                    model = data.generate(seed, suite)
                    self.assertEqual(
                        case["original"], data.mps(model._replace(witness={}))
                    )
                    self.assertEqual(int(case["objective"]), data.optimum(model))
                    self.assertEqual(case["name"], f"slack_steps-{suite}-{seed}")
                    # Check the emitted decimal sides at binary64 precision.
                    activity = dict.fromkeys(model.rows, Fraction(0))
                    for name, column in model.columns.items():
                        x = Fraction(model.witness[name], model.scale)
                        self.assertEqual(x, float(x))
                        for equation, a in column.items():
                            if equation != "obj":
                                activity[equation] += a * x
                    for row, (side, rhs) in model.rows.items():
                        value = activity[row]
                        if side == "E":
                            self.assertEqual(value, Fraction(rhs))
                        elif side == "L":
                            self.assertLessEqual(value, rhs)
                        else:
                            self.assertGreaterEqual(value, rhs)

    def test_exact_points_on_the_parsed_files(self):
        import highspy

        with TemporaryDirectory() as work:
            for panel in data.PANELS:
                for suite in data.suites(panel):
                    for seed in (72145, 72146):
                        model = data.generate(seed, suite)
                        path = Path(work) / "raw.mps"
                        path.write_text(data.mps(model))
                        solver = highspy.Highs()
                        solver.silent()
                        self.assertEqual(
                            solver.readModel(str(path)), highspy.HighsStatus.kOk
                        )
                        solver.ensureRowwise()
                        lp = solver.getLp()
                        self.assertEqual(len(lp.col_names_), len(model.columns))
                        self.assertEqual(len(lp.row_names_), len(model.rows))
                        point = [
                            Fraction(model.witness[j], model.scale)
                            for j in lp.col_names_
                        ]
                        cost = Fraction(lp.offset_)
                        for j, value in enumerate(point):
                            self.assertLessEqual(float(lp.col_lower_[j]), value)
                            self.assertLessEqual(value, float(lp.col_upper_[j]))
                            binary = model.bounds.get(lp.col_names_[j], 0) is None
                            self.assertEqual(
                                lp.integrality_[j] == highspy.HighsVarType.kInteger,
                                binary,
                            )
                            cost += Fraction(float(lp.col_cost_[j])) * value
                        self.assertEqual(cost, data.optimum(model))
                        a = lp.a_matrix_
                        for i in range(len(lp.row_names_)):
                            actual = sum(
                                point[a.index_[k]] * Fraction(float(a.value_[k]))
                                for k in range(a.start_[i], a.start_[i + 1])
                            )
                            self.assertLessEqual(float(lp.row_lower_[i]), actual)
                            self.assertLessEqual(actual, float(lp.row_upper_[i]))

    def test_small_costs_with_highs_in_smaller_row_units(self):
        # The unscaled rows can exceed 10^10. Use exactly equivalent
        # row units for a separate cost check. All jkopt trials still
        # use the original models and their original row tolerances.
        for panel in data.PANELS:
            for suite in data.suites(panel)[:2]:
                for seed in (72145, 72146):
                    example = data.generate(seed, suite)
                    rows = {
                        r: (side, b / 4096) for r, (side, b) in example.rows.items()
                    }
                    cols = {
                        j: {r: a if r == "obj" else a / 4096 for r, a in terms.items()}
                        for j, terms in example.columns.items()
                    }
                    scaled = example._replace(rows=rows, columns=cols)
                    with self.subTest(suite=suite, seed=seed):
                        self.assert_highs_optimum(
                            data.mps(scaled), data.optimum(example)
                        )

    def test_reject_an_inexact_point_an_infeasible_point_and_a_wrong_bound(self):
        example = data.generate(11983, "grid-3")
        witness = example.witness.copy()
        witness["s0"] += 1
        with self.assertRaisesRegex(ValueError, "inexact witness"):
            data.optimum(example._replace(witness=witness))
        witness["s0"] += example.scale - 1
        with self.assertRaisesRegex(ValueError, "witness fails"):
            data.optimum(example._replace(witness=witness))
        witness = example.witness.copy()
        witness["z0"] = 1
        with self.assertRaisesRegex(ValueError, "nonbinary"):
            data.optimum(example._replace(witness=witness))
        witness = example.witness.copy()
        witness["x0"] = (example.lower["x0"] - 1) * example.scale
        with self.assertRaisesRegex(ValueError, "continuous"):
            data.optimum(example._replace(witness=witness))

        # Invert every price without changing the feasible assignment.
        for column in example.columns.values():
            if "obj" in column:
                column["obj"] = -column["obj"]
        with self.assertRaisesRegex(ValueError, "relaxation bound"):
            data.optimum(example)

    def test_reject_unknown_families(self):
        for suite in ("counts-9", "free-5"):
            with self.assertRaises(ValueError):
                data.generate(0, suite)


if __name__ == "__main__":
    unittest.main()
