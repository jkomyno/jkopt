"""Full-graph capture, including AOTAutograd, against independent KKT solves."""

import unittest

import torch
from jkopt import QuadraticLayer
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

    def test_mixed_lifetimes_and_boundary(self):
        # x0 + x1 = 1, x0 <= cap. Swap which sample binds before either backward.
        c = torch.tensor([[0.0, 0.0], [-2.0, 0.0]], requires_grad=True)
        b = c.new_tensor([[1, 0.75], [1, 0.75]], requires_grad=True)
        a = c.new_ones(3, requires_grad=True)
        d = c.new_ones(2, requires_grad=True)
        r = c.new_zeros(2, requires_grad=True)
        model = QuadraticLayer(
            torch.tensor([0, 2, 3]),
            torch.tensor([0, 1, 0]),
            a,
            d,
            r,
            inequalities=torch.tensor([False, True]),
        )
        compiled = torch.compile(model, backend="aot_eager", fullgraph=True)
        first = compiled(c, b)
        second = compiled(c.flip(0), b)
        assert_close(first, c.new_tensor([[0.5, 0.5], [0.75, 0.25]]))
        assert_close(second, first.flip(0))
        loss = first[0, 0] + 2 * first[1, 0] + second[0, 1]
        eager = model(c, b)
        ref = eager[0, 0] + 2 * eager[1, 0] + model(c.flip(0), b)[0, 1]
        inputs = c, b, a, d, r
        grads = torch.autograd.grad(loss, inputs)
        assert_close(grads, torch.autograd.grad(ref, inputs))
        assert_close(grads[1], c.new_tensor([[1.5, -1], [0, 2]]))

        with torch.no_grad():
            b[0, 1] = 0.5
        ambiguous = compiled(c, b)
        with self.assertRaisesRegex(RuntimeError, "boundary"):
            ambiguous.sum().backward()

    def test_coefficient_snapshots(self):
        c, b, a, d, r = problem()
        model = layer(a.detach(), d.detach(), r.detach())
        compiled = torch.compile(model, backend="aot_eager", fullgraph=True)
        ref = torch.autograd.grad(dense(c, b, a, d, r).sum(), c)
        x = compiled(c, b)
        # NumPy shares storage and bypasses PyTorch's version counter.
        model.curvature.numpy()[0] *= 2
        assert_close(torch.autograd.grad(x.sum(), c), ref)
        with torch.inference_mode():
            assert_close(compiled(c, b), dense(c, b, a, d, r))

        changed = compiled(c, b)
        model.curvature.add_(1)
        with self.assertRaisesRegex(RuntimeError, "modified by an inplace operation"):
            changed.sum().backward()
