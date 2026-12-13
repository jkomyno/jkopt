# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Read converted QPs independently through HiGHS."""

import io
import tempfile
import unittest
from pathlib import Path

import highspy
import numpy as np
from fetch_convex import qps, read_mpc, read_qplib


def read_back(qp):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "tiny.mps"
        path.write_bytes(qps("tiny", qp))
        solver = highspy.Highs()
        solver.silent()
        if solver.readModel(str(path)) != highspy.HighsStatus.kOk:
            raise ValueError("HiGHS rejected QPS")
        return solver.getModel()


class ConversionTest(unittest.TestCase):
    def test_triangular_objective_and_infinite_defaults(self):
        data = b"""TINY
CCL
minimize
2 # columns
1 # rows
3 # quadratic terms
1 1 50
2 1 4
2 2 6
-1 # default cost
1
2 7
0 # offset
1 # nonzeros
1 2 5
1e20 # infinity
-1e20
0
3
0
-1e20
1
2 -2
1e20
0
"""
        model = read_back(read_qplib("tiny", data))
        np.testing.assert_equal(model.hessian_.value_, [50, 2, 6])
        np.testing.assert_equal(model.lp_.col_cost_, [-1, 7])
        np.testing.assert_equal(model.lp_.col_lower_, [-np.inf, -2])
        np.testing.assert_equal(model.lp_.row_lower_, [-np.inf])
        np.testing.assert_equal(model.lp_.row_upper_, [3])
        with self.assertRaises(ValueError):
            read_qplib("tiny", data.replace(b"CCL", b"CCI"))

    def test_sparse_mpc_keeps_equalities_and_variable_bounds(self):
        data = io.BytesIO()
        np.savez(
            data,
            P=np.eye(2),
            q=np.zeros(2),
            G=np.array([[1.0, 0]]),
            h=np.array([4.0]),
            A=np.array([[1.0, -1.0]]),
            b=np.array([2.0]),
            lb=np.array([-np.inf, 0]),
            ub=np.array([np.inf, 5.0]),
        )
        model = read_back(read_mpc("quadcmpc3", data.getvalue()))
        np.testing.assert_equal(model.lp_.row_lower_, [-np.inf, 2])
        np.testing.assert_equal(model.lp_.row_upper_, [4, 2])
        np.testing.assert_equal(model.lp_.col_lower_, [-np.inf, 0])
        np.testing.assert_equal(model.lp_.col_upper_, [np.inf, 5])


if __name__ == "__main__":
    unittest.main()
