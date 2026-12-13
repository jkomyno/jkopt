"""Frozen projections for wide problems, including real CUDA graph replay."""

import unittest

import torch
from jkopt import QuadraticLayer
from torch.testing import assert_close


def wide(device, dtype=torch.float64):
    n = 2048
    return QuadraticLayer(
        torch.tensor([0, n], device=device),
        torch.arange(n, device=device),
        torch.ones(n, dtype=dtype, device=device),
        torch.ones(n, dtype=dtype, device=device),
        torch.zeros(1, dtype=dtype, device=device),
    )


def reference(c, b):
    return (b + c.sum(1, keepdim=True)) / c.shape[1] - c


def step(model, c, b):
    x = model(c, b)
    return x, *torch.autograd.grad(x.sin().sum(), (c, b))


class GraphTests(unittest.TestCase):
    def test_compact(self):
        for dtype in [torch.float32, torch.float64]:
            model = wide("cpu", dtype)
            with self.assertRaisesRegex(ValueError, "workspace"):
                model.fixed()
            compact = model.fixed(compact=True)
            self.assertEqual(sum(v.numel() for v in compact.buffers()), 4097)
            model.curvature.zero_()
            c = torch.randn(2048, 4, dtype=dtype).T.requires_grad_()
            b = torch.randn(4, 1, dtype=dtype, requires_grad=True)
            assert_close(step(compact, c, b), step(reference, c, b))

    def test_compact_compliant_rows(self):
        model = QuadraticLayer(
            torch.tensor([0, 2, 4]),
            torch.tensor([0, 1, 1, 2]),
            torch.tensor([1.0, -2.0, 0.5, 3.0]),
            torch.tensor([2.0, 1.0, 4.0]),
            torch.tensor([0.0, 0.25]),
        ).double()
        c = torch.randn(6, 3, dtype=torch.double, requires_grad=True)
        b = torch.randn(6, 2, dtype=torch.double, requires_grad=True)
        projected = torch.compile(
            model.fixed(compact=True), backend="aot_eager", fullgraph=True
        )
        assert_close(step(projected, c, b), step(model, c, b))

    @unittest.skipUnless(torch.cuda.is_available(), "requires CUDA")
    def test_replay(self):
        stream = torch.cuda.Stream()
        stream.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(stream):
            project = wide("cuda").fixed(compact=True)
            c = torch.randn(
                32, 2048, device="cuda", dtype=torch.double, requires_grad=True
            )
            b = torch.randn(
                32, 1, device="cuda", dtype=torch.double, requires_grad=True
            )
            for _ in range(3):
                step(project, c, b)
            graph = torch.cuda.CUDAGraph()
            with torch.cuda.graph(graph, stream=stream):
                results = step(project, c, b)
            for _ in range(5):
                with torch.no_grad():
                    c.normal_()
                    b.normal_()
                graph.replay()
                assert_close(results, step(reference, c, b))
        torch.cuda.current_stream().wait_stream(stream)
