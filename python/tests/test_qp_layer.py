"""Tests for the general differentiable QpLayer (requires torch + direct)."""

from __future__ import annotations

import importlib.util
import math
import unittest

import torch

import jkopt


@unittest.skipUnless(
    importlib.util.find_spec("torch") is not None and jkopt.has_direct(),
    "requires torch and direct feature",
)
class TestQpLayer(unittest.TestCase):
    def test_qp_layer_forward_and_backward(self) -> None:
        from jkopt.qp_layer import QpLayer

        # min 0.5*(2 x^2 + 4 y^2) + c^T x  s.t.  x + y <= 10, x, y >= 0
        # Unconstrained optimum at x = [-c0/2, -c1/4]
        layer = QpLayer(
            a_row_ptr=torch.tensor([0, 2]),
            a_col_idx=torch.tensor([0, 1]),
            q_row_ptr=torch.tensor([0, 1, 2]),
            q_col_idx=torch.tensor([0, 1]),
        )
        c = torch.tensor([-2.0, -4.0], dtype=torch.float64, requires_grad=True)
        a_val = torch.tensor([1.0, 1.0], dtype=torch.float64, requires_grad=True)
        rlo = torch.tensor([-math.inf], dtype=torch.float64)
        rhi = torch.tensor([10.0], dtype=torch.float64)
        vlo = torch.tensor([0.0, 0.0], dtype=torch.float64)
        vhi = torch.tensor([math.inf, math.inf], dtype=torch.float64)
        q_val = torch.tensor([2.0, 4.0], dtype=torch.float64, requires_grad=True)

        x, y = layer(c, a_val, rlo, rhi, vlo, vhi, q_val)
        torch.testing.assert_close(x, torch.tensor([1.0, 1.0], dtype=torch.float64), atol=1e-6, rtol=1e-6)
        torch.testing.assert_close(y, torch.tensor([0.0], dtype=torch.float64), atol=1e-6, rtol=1e-6)

        # loss = 0.5 * sum(x^2)  =>  d(loss)/dc = -Q^{-1} x = [-0.5, -0.25]
        loss = 0.5 * x.square().sum()
        loss.backward()
        assert c.grad is not None
        torch.testing.assert_close(
            c.grad, torch.tensor([-0.5, -0.25], dtype=torch.float64), atol=1e-5, rtol=1e-5
        )
        # Active constraint is slack, so d(loss)/da = 0
        assert a_val.grad is not None
        torch.testing.assert_close(
            a_val.grad, torch.tensor([0.0, 0.0], dtype=torch.float64), atol=1e-6, rtol=1e-6
        )
        # d(loss)/dQ_ii = -Q_ii^{-1} x_i^2 = [-0.5, -0.25] -> factor 0.5 in 0.5 x^T Q x gives [-0.5, -0.25]
        assert q_val.grad is not None
        torch.testing.assert_close(
            q_val.grad, torch.tensor([-0.5, -0.25], dtype=torch.float64), atol=1e-5, rtol=1e-5
        )


if __name__ == "__main__":
    unittest.main()
