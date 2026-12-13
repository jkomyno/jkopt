"""Run with a CUDA-enabled PyTorch installation on an NVIDIA device."""

import unittest

import torch
from jkopt import QuadraticLayer
from test_fuzz import case, dense_result
from torch.testing import assert_close
from torch.utils._python_dispatch import TorchDispatchMode
from torch.utils._pytree import tree_leaves


class _DeviceOnly(TorchDispatchMode):
    """Allow scalar convergence checks, reject host tensor materialization."""

    def __torch_dispatch__(self, func, types, args=(), kwargs=None):
        result = func(*args, **(kwargs or {}))
        for tensor in tree_leaves(result):
            if isinstance(tensor, torch.Tensor) and not tensor.is_cuda:
                raise AssertionError(f"{func} produced a host tensor")
        return result


@unittest.skipUnless(torch.cuda.is_available(), "requires CUDA")
class CudaTests(unittest.TestCase):
    def test_stream_and_adjoint(self):
        with torch.cuda.stream(torch.cuda.Stream()):
            for seed in range(48):
                with self.subTest(seed=seed):
                    ptr, rows, cols, inputs, upstream = case(seed)
                    expected = dense_result(rows, cols, inputs, upstream)
                    variables = tuple(
                        t.detach().cuda().requires_grad_() for t in inputs
                    )
                    c, b, a, d, r = variables
                    layer = QuadraticLayer(ptr.cuda(), cols.cuda(), a, d, r)
                    g = upstream.cuda()
                    with _DeviceOnly():
                        x = layer(c, b)
                        actual = (x, *torch.autograd.grad(x, variables, g))
                    tol = 2e-6 if c.dtype == torch.float32 else 2e-8
                    for got, ref in zip(actual, expected, strict=True):
                        self.assertEqual(got.device, c.device)
                        assert_close(got, ref.to(c), rtol=tol, atol=tol)

    def test_reject_mixed_devices_and_mutation(self):
        ptr, _, cols, inputs, _ = case(3)
        c, b, a, d, r = inputs
        model = QuadraticLayer(ptr, cols, a, d, r).cuda()
        with self.assertRaisesRegex(ValueError, "same device"):
            model(c.cuda(), b)
        x = model(c.cuda(), b.cuda())
        with torch.no_grad():
            model.curvature.mul_(2)
        with self.assertRaisesRegex(RuntimeError, "modified by an inplace operation"):
            x.sum().backward()

    def test_tiled_projection(self):
        # Exercise a second sparse tile and a partial final tile.
        n, batch = 1025, 1024
        a = torch.ones(n, device="cuda", dtype=torch.float64, requires_grad=True)
        model = QuadraticLayer(
            torch.tensor([0, n], device="cuda"),
            torch.arange(n, device="cuda"),
            a,
            torch.ones_like(a),
            a.new_zeros(1),
        )
        c = torch.linspace(-1, 1, n, device="cuda", dtype=a.dtype).expand(batch, n)
        b = c.new_ones(batch, 1).requires_grad_()
        x = model(c, b)
        da, db = torch.autograd.grad(x.sum(), (a, b))
        assert_close(x, -c + 1 / n)
        assert_close(da, -x.sum(0))
        assert_close(db, torch.ones_like(b))

    def test_higher_and_compiled(self):
        from test_higher import hvp
        from test_layer import dense, layer, problem

        for method in ("sparse", "cholesky"):
            inputs = tuple(t.detach().cuda().requires_grad_() for t in problem())
            c, b, a, d, r = inputs
            model = layer(a, d, r).cuda()
            model.method = method
            actual = hvp(model(c, b).sin().sum(), inputs)
            expected = hvp(dense(*inputs).sin().sum(), inputs)
            assert_close(actual, expected, rtol=1e-6, atol=1e-7)
            compiled = torch.compile(model, fullgraph=True, backend="aot_eager")
            x = compiled(c, b)
            ref = dense(*inputs)
            assert_close(x, ref)
            assert_close(
                torch.autograd.grad(x.sum(), inputs),
                torch.autograd.grad(ref.sum(), inputs),
            )

    def test_higher_distinct_faces(self):
        from test_higher import hvp

        c = torch.tensor([[-2.0], [0.1], [3.0]], device="cuda", dtype=torch.double)
        inputs = c, c.new_ones(3, 2), c.new_tensor([1.0, -1.0]), c.new_ones(1)
        c, b, a, d = (t.requires_grad_() for t in inputs)
        model = QuadraticLayer(
            torch.arange(3, device="cuda"),
            torch.tensor([0, 0], device="cuda"),
            a,
            d,
            c.new_zeros(2),
            inequalities=torch.ones(2, dtype=torch.bool, device="cuda"),
        )
        x = model(c, b)
        ref = torch.stack((b[0, 0] / a[0], -c[1, 0] / d[0], b[2, 1] / a[1]))
        assert_close(x[:, 0], ref)
        assert_close(hvp(x.sin().sum(), inputs), hvp(ref.sin().sum(), inputs))
