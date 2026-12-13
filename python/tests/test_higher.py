"""Check implicit derivatives without differentiating a numerical iteration."""

import os
import unittest

import torch
from jkopt import QuadraticLayer
from jkopt._device import DeviceSolve
from test_fuzz import case, dense_solution
from test_layer import dense, layer, problem
from torch.testing import assert_close


def hvp(loss, variables):
    grads = torch.autograd.grad(loss, variables, create_graph=True)
    dot = sum(
        (g * torch.arange(1, g.numel() + 1, device=g.device).view_as(g)).sum()
        for g in grads
    )
    return torch.autograd.grad(dot, variables)


class HigherTests(unittest.TestCase):
    def test_all_equality_inputs(self):
        for method in ("sparse", "cholesky"):

            def solve(c, b, a, d, r, method=method):
                model = layer(a, d, r)
                model.method = method
                return model(c, b)

            with self.subTest(method=method):
                self.assertTrue(torch.autograd.gradgradcheck(solve, problem()))

    def test_distinct_faces(self):
        # The first sample hits the upper limit, the third the lower limit.
        def solve(c, b, a, d):
            return QuadraticLayer(
                torch.arange(3),
                torch.tensor([0, 0]),
                a,
                d,
                c.new_zeros(2),
                inequalities=torch.ones(2, dtype=torch.bool),
            )(c, b)

        c = torch.tensor([[-2.0], [0.1], [3.0]], dtype=torch.double)
        inputs = c, c.new_ones(3, 2), c.new_tensor([1.0, -1.0]), c.new_ones(1)
        self.assertTrue(
            torch.autograd.gradgradcheck(
                solve, tuple(t.requires_grad_() for t in inputs)
            )
        )

    def test_hessian_vector_against_dense_kkt(self):
        for dtype in (torch.float32, torch.float64):
            for method in ("sparse", "cholesky", "pcg"):
                with self.subTest(method=method, dtype=dtype):
                    c, b, a, d, r = problem(dtype)
                    inputs = c.T.contiguous().T, b, a, d, r
                    model = layer(a, d, r)
                    if method == "pcg":
                        x = DeviceSolve.apply(
                            None,
                            model.row_ptr,
                            model.col_idx,
                            a,
                            d,
                            r,
                            inputs[0],
                            b,
                            1e-10,
                        )
                    else:
                        model.method = method
                        x = model(inputs[0], b)
                    # A second outstanding graph must not overwrite the first.
                    model(inputs[0].flip(0), b)
                    actual = hvp(x.sin().sum(), inputs)
                    reference = hvp(dense(*inputs).sin().sum(), inputs)
                    assert_close(
                        actual,
                        reference,
                        atol=3e-5 if dtype == torch.float32 else 1e-7,
                        rtol=1e-5,
                    )

    def test_random_hessian_products(self):
        start = int(os.getenv("JKOPT_FUZZ_SEED", "0"))
        count = int(os.getenv("JKOPT_FUZZ_CASES", "48"))
        self.assertGreater(count, 0)
        for seed in range(start, start + count):
            with self.subTest(seed=seed):
                ptr, rows, cols, inputs, _ = case(seed)
                variables = tuple(t.detach().double().requires_grad_() for t in inputs)
                c, b, a, d, r = variables
                reference = dense_solution(rows, cols, variables)
                expected = hvp(reference.sin().sum(), variables)
                for method in ("sparse", "cholesky"):
                    model = QuadraticLayer(ptr, cols, a, d, r, method=method)
                    actual = hvp(model(c, b).sin().sum(), variables)
                    assert_close(actual, expected, atol=1e-6, rtol=1e-6)

    def test_individual_coefficients(self):
        for index in (0, 2, 4):
            with self.subTest(index=index):
                data = [t.detach() for t in problem()]
                variable = data[index].requires_grad_()
                c, b, a, d, r = data
                x = layer(a, d, r)(c, b)
                assert_close(
                    hvp(x.square().sum(), (variable,)),
                    hvp(dense(*data).square().sum(), (variable,)),
                )
