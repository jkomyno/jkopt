"""Full-graph capture, including AOTAutograd, against independent KKT solves."""

import unittest

import torch
from test_layer import dense, layer, problem
from torch.testing import assert_close


@unittest.skipUnless(
    hasattr(torch.library, "custom_op"), "requires torch.library.custom_op"
)
class CompileTests(unittest.TestCase):
    def test_equalities(self):
        for method, dtype in (
            ("auto", torch.float64),
            ("sparse", torch.float32),
            ("cholesky", torch.float64),
        ):
            with self.subTest(method=method):
                c, b, a, d, _ = problem(dtype)
                r = c.new_tensor([0, 0.7], requires_grad=True)
                model = layer(a, d, r)
                model.method = method
                compiled = torch.compile(
                    model, backend="aot_eager", fullgraph=True, dynamic=True
                )
                for batch in (2, 5):
                    costs = c.T.repeat(1, batch)[:, :batch].T
                    targets = b.T.repeat(1, batch)[:, :batch].T
                    inputs = costs, targets, a, d, r
                    x = compiled(costs, targets)
                    ref = dense(*inputs)
                    assert_close(x, ref)
                    g = torch.arange(3 * batch, dtype=dtype).view(3, batch).T
                    assert_close(
                        torch.autograd.grad(x, inputs, g),
                        torch.autograd.grad(ref, inputs, g),
                    )
                    with torch.no_grad():
                        d.add_(0.25)
