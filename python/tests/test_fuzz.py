"""Reproducible differential fuzzing of the installed quadratic layer."""

import os
import random
import unittest
from functools import partial

import torch
from jkopt import QuadraticLayer
from jkopt._device import DeviceSolve
from torch.testing import assert_close


def case(seed):
    rng = random.Random(seed)
    gen = torch.Generator().manual_seed(seed)
    dtype = rng.choice([torch.float32, torch.float64])
    index = rng.choice([torch.int32, torch.int64])
    m, n, batch = rng.randint(1, 9), rng.randint(1, 10), rng.randint(1, 6)
    hard = rng.randint(0, min(m, n))
    density = rng.choice([0, 0.15, 0.5, 1])

    def rand(*shape):
        return torch.rand(*shape, generator=gen, dtype=dtype)

    # Give the hard rows a strictly dominant square minor. Soft rows may
    # repeat, contain explicit zeros or have no stored coefficients at all.
    mask = rand(m, n) < density
    mask[:hard, :hard].diagonal().fill_(True)
    rows, cols = mask.nonzero(as_tuple=True)
    ptr = torch.cat((torch.zeros(1, dtype=index), mask.sum(1).cumsum(0).to(index)))
    values = (rand(len(cols)) - 0.5) * 2
    values[rows < hard] *= 0.05
    values[(rows == cols) & (rows < hard)] = 1
    if len(values) and rows[-1] >= hard:
        values[-1] = 0
    d, r = 0.5 + rand(n), 0.25 + rand(m)
    r[:hard] = 0
    c, b = rand(n, batch).T - 0.5, rand(m, batch).T - 0.5
    if batch > 1:
        c[0].zero_()
        b[0].zero_()
    inputs = tuple(t.requires_grad_() for t in (c, b, values, d, r))
    return ptr, rows, cols.to(index), inputs, rand(n, batch).T - 0.5


def dense_solution(rows, cols, inputs):
    # Independent double-precision KKT solve, including PyTorch's own adjoint.
    c, b, values, d, r = inputs
    a = c.new_zeros(r.numel(), d.numel())
    a[rows, cols.long()] = values
    matrix = torch.cat((torch.cat((d.diag(), -a.T), 1), torch.cat((a, r.diag()), 1)))
    return torch.linalg.solve(matrix, torch.cat((-c, b), 1).T).T[:, : d.numel()]


def dense_result(rows, cols, inputs, upstream):
    variables = tuple(t.detach().double().requires_grad_() for t in inputs)
    x = dense_solution(rows, cols, variables)
    return x, *torch.autograd.grad(x, variables, upstream.double())


class DifferentialFuzz(unittest.TestCase):
    def test_sparse_layer(self):
        start = int(os.getenv("JKOPT_FUZZ_SEED", "0"))
        count = int(os.getenv("JKOPT_FUZZ_CASES", "48"))
        self.assertGreater(count, 0)
        for seed in range(start, start + count):
            with self.subTest(seed=seed):
                ptr, rows, cols, inputs, upstream = case(seed)
                c, b, a, d, r = inputs
                expected = dense_result(rows, cols, inputs, upstream)
                model = QuadraticLayer(ptr, cols, a, d, r)

                # Also run the device algorithm on CPU for every CI seed.
                device = partial(
                    DeviceSolve.apply, None, ptr, cols, a, d, r, c, b, model.tolerance
                )

                factored = QuadraticLayer(ptr, cols, a, d, r, method="cholesky")
                tol = 2e-6 if c.dtype == torch.float32 else 2e-8
                geometry = QuadraticLayer(ptr, cols, a.detach(), d.detach(), r.detach())
                for compact in (False, True):
                    projection = geometry.fixed(compact=compact)(c, b)
                    projected = (
                        projection,
                        *torch.autograd.grad(projection, (c, b), upstream),
                    )
                    for got, ref in zip(projected, expected[:3], strict=True):
                        assert_close(got, ref.to(c.dtype), rtol=tol, atol=tol)
                for x in (model(c, b), device(), factored(c, b)):
                    actual = (x, *torch.autograd.grad(x, inputs, upstream))
                    for got, ref in zip(actual, expected, strict=True):
                        assert_close(got, ref.to(c.dtype), rtol=tol, atol=tol)

                # Corrupt a previously valid model after warming the cache.
                if seed % 2 and cols.numel():
                    cols[seed % len(cols)] = -1 if seed % 3 else len(d)
                else:
                    ptr[seed % len(ptr)] = -1
                with self.assertRaises(ValueError):
                    model(c, b)
                with self.assertRaises(ValueError):
                    device()
                with self.assertRaises(ValueError):
                    factored(c, b)
