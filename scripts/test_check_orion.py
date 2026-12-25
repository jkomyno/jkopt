# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Negative controls for replay of the public comparison points."""

import unittest
from types import SimpleNamespace

import highspy
from check_orion import coordinates, evaluate


class PointTest(unittest.TestCase):
    def test_sparse_entries_require_an_explicit_default(self):
        record = {"values": [["y", 1.5]]}
        with self.assertRaises(ValueError):
            coordinates(["x", "y"], record)
        self.assertEqual(coordinates(["x", "y"], dict(record, default_value=0)), [0, 1.5])

    def test_invalid_columns(self):
        for entries in [[["x", 1], ["x", 0]], [["other", 0]], [["x", float("nan")]]]:
            with self.subTest(entries=entries), self.assertRaises(ValueError):
                coordinates(["x"], {"values": entries})

    def test_half_hessian_cross_term_and_original_rows(self):
        # 1/2 x'Qx = x² + 3xy + 4y². At (2,1) this is 14.
        q = SimpleNamespace(dim_=2, format_=highspy.HessianFormat.kTriangular,
                            start_=[0, 2, 3], index_=[0, 1, 1], value_=[2., 3., 8.])
        a = SimpleNamespace(start_=[0, 2], index_=[0, 1], value_=[2., -1.])
        lp = SimpleNamespace(col_names_=["x", "y"], offset_=0., col_cost_=[0., 0.],
                             col_lower_=[0., 0.], col_upper_=[3., 3.], integrality_=[],
                             row_lower_=[1.], row_upper_=[2.5], a_matrix_=a)
        model = SimpleNamespace(lp_=lp, hessian_=q)
        record = {"values": [["y", 1], ["x", 2]], "objective": 14.}
        self.assertEqual(evaluate(model, record), (14., 0.5))
        with self.assertRaisesRegex(ValueError, "objective"):
            evaluate(model, dict(record, objective=28.))
        lp.integrality_ = [highspy.HighsVarType.kInteger, highspy.HighsVarType.kContinuous]
        self.assertEqual(evaluate(model, {"values": [["x", 1.5], ["y", 1]],
                                          "objective": 10.75}), (10.75, 0.5))


if __name__ == "__main__":
    unittest.main()
