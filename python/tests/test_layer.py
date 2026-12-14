"""Exercise the installed wheel against an independent dense KKT solve."""

import copy
import doctest
import unittest

import jkopt.layer
import torch
from jkopt import QuadraticLayer
from jkopt._device import DeviceSolve
from torch.testing import assert_close


def problem(dtype=torch.float64):
    def tensor(data):
        return torch.tensor(data, dtype=dtype, requires_grad=True)

    return (
        tensor([[0.1, 2, -1], [-3, 0.4, 1]]),
        tensor([[2, 4], [-1, 3]]),
        tensor([1, -2, 0.4, 1.5, -1]),
        tensor([1, 2, 0.5]),
        tensor([0.3, 0.7]),
    )


def layer(values, curvature, compliance):
    return QuadraticLayer(
        torch.tensor([0, 2, 5], dtype=torch.int32),
        torch.tensor([0, 2, 0, 1, 2]),
        values,
        curvature,
        compliance,
    )


def dense(c, b, values, d, r):
    a = c.new_zeros(2, 3)
    a[0, [0, 2]] = values[:2]
    a[1] = values[2:]
    kkt = torch.cat((torch.cat((d.diag(), -a.T), 1), torch.cat((a, r.diag()), 1)))
    rhs = torch.cat((-c, b), 1)
    return torch.linalg.solve(kkt, rhs.T).T[:, :3]


class LayerTests(unittest.TestCase):
    def test_fixed_snapshot_gradients_and_mutation(self):
        for dtype in (torch.float32, torch.float64):
            c, b, a, d, r = problem(dtype)
            with self.assertRaisesRegex(ValueError, "frozen"):
                layer(a, d, r).fixed()
            r = r.detach()
            r[0] = 0
            model = layer(a.detach().clone(), d.detach(), r)
            with torch.inference_mode():
                fixed = model.fixed()
            model.values.zero_()
            x = fixed(c, b)
            ref = dense(c, b, a, d, r)
            assert_close(x, ref)
            assert_close(
                torch.autograd.grad(x.square().sum(), (c, b)),
                torch.autograd.grad(ref.square().sum(), (c, b)),
            )
            with self.assertRaises(ValueError):
                fixed(c[:, :2], b)

    def test_factor_refresh_and_saved_graph(self):
        c, b, a, d, r = problem()
        model = layer(a, d, r)
        model.method = "cholesky"
        with torch.inference_mode():
            assert_close(model(c, b), dense(c, b, a, d, r))
        first = model(c, b)
        with torch.no_grad():
            # External writes through shared storage bypass version counters.
            model.curvature.numpy()[0] *= 2
            assert_close(model(c, b), dense(c, b, a, d, r))
        # The first adjoint must still use the original factor.
        original = dense(c, b, a, d.new_tensor([1, 2, 0.5]), r)
        assert_close(
            torch.autograd.grad(first.sum(), c), torch.autograd.grad(original.sum(), c)
        )

    def test_factor_limits(self):
        c, b, a, d, r = problem()
        model = layer(a, d, r)
        model.method = "cholesky"
        model.compliance = r.new_ones(513)
        with self.assertRaisesRegex(ValueError, "workspace"):
            model(c, b.new_ones(2, 513))

    def test_dependent_hard_rows_even_with_consistent_targets(self):
        ptr, cols = torch.tensor([0, 2, 4]), torch.tensor([0, 1, 0, 1])
        values, d, r = torch.ones(4), torch.ones(2), torch.zeros(2)
        c, b = torch.zeros(1, 2), torch.zeros(1, 2)
        with self.assertRaisesRegex(ValueError, "hard equality"):
            QuadraticLayer(ptr, cols, values, d, r)(c, b)
        with self.assertRaisesRegex(ValueError, "hard equality"):
            DeviceSolve.apply(None, ptr, cols, values, d, r, c, b, 1e-10)

    def test_dense_forward_and_all_five_gradients(self):
        for dtype in (torch.float64, torch.float32):
            c, b, a, d, r = problem(dtype)
            # Mixed hard and soft constraints, noncontiguous inputs and upstream.
            r = torch.tensor([0, 0.7], dtype=dtype, requires_grad=True)
            inputs = (c.T.contiguous().T, b.T, a, d, r)
            actual = layer(a, d, r)(*inputs[:2])
            expected = dense(*inputs)
            upstream = torch.arange(6, dtype=dtype).view(3, 2).T
            assert_close(actual, expected)
            grads = torch.autograd.grad(actual, inputs, upstream)
            reference = torch.autograd.grad(expected, inputs, upstream)
            for g, ref in zip(grads, reference, strict=True):
                assert_close(g, ref)

    def test_gradients_scale_with_the_upstream(self):
        for method in ("sparse", "cholesky"):
            for create_graph in (False, True):
                inputs = problem()
                model = layer(*inputs[2:])
                model.method, model.tolerance = method, 1e-4
                x = model(*inputs[:2])
                upstream = torch.tensor([[1.0, 2, -1], [0.2, -0.4, 3]]).double()

                def grad(scale, x=x, inputs=inputs, upstream=upstream):
                    return torch.autograd.grad(
                        x,
                        inputs,
                        upstream * scale,
                        retain_graph=True,
                        create_graph=create_graph,
                    )

                for scale in (2.0**-60, 2.0**40):
                    for g, ref in zip(grad(scale), grad(1.0), strict=True):
                        assert_close(g / scale, ref, rtol=1e-12, atol=0)

    def test_gradcheck(self):
        def solve(c, b, a, d, r):
            return layer(a, d, r)(c, b)

        self.assertTrue(torch.autograd.gradcheck(solve, problem()))

    def test_saved_graph_and_updated_model(self):
        c, b, a, d, r = problem()
        model = layer(torch.nn.Parameter(a), d.detach(), r.detach())
        self.assertEqual(list(dict(model.named_parameters())), ["values"])
        initial = copy.deepcopy(model.state_dict())
        optimizer = torch.optim.SGD(model.parameters(), lr=0.01)
        first = model(c, b)
        second = model(c[:1], b[:1])
        (first.sum() + second.sum()).backward()
        expected = dense(c, b, a, d, r)
        (expected.sum() + expected[:1].sum()).backward()
        assert_close(model.values.grad, a.grad)
        optimizer.step()
        with torch.no_grad():
            changed = model(c, b)
            self.assertFalse(torch.allclose(changed, first))
            assert_close(changed, dense(c, b, model.values, d, r))
            model.load_state_dict(initial)
            assert_close(model(c, b), first)
            assert_close(copy.deepcopy(model)(c, b), first)

    def test_mutated_coefficients_are_detected(self):
        c, b, a, d, r = problem()
        model = layer(a, d, r)
        first = model(c, b)
        with torch.no_grad():
            a.add_(1)
        with self.assertRaisesRegex(RuntimeError, "modified by an inplace operation"):
            first.sum().backward()
        with torch.inference_mode():
            assert_close(model(c, b), dense(c, b, a, d, r))

    def test_float32_overflow_in_solution_and_adjoint(self):
        model = QuadraticLayer(
            torch.tensor([0, 1]),
            torch.tensor([0]),
            torch.ones(1),
            torch.tensor([1.0, 1e-20]),
            torch.zeros(1),
        )
        large = torch.tensor([[0.0, 1e20]])
        with self.assertRaisesRegex(RuntimeError, "float32"):
            model(large, torch.zeros(1, 1))
        costs = torch.zeros(1, 2, requires_grad=True)
        x = model(costs, torch.zeros(1, 1))
        with self.assertRaisesRegex(RuntimeError, "float32"):
            x.backward(large)

    def test_reject_invalid_inputs(self):
        c, b, a, d, r = problem()
        model = layer(a, d, r)
        for bad_c, bad_b in (
            (c.flatten(), b),
            (c[:1], b),
            (c[:0], b[:0]),
            (c, b.to("meta")),
            (c * torch.nan, b),
        ):
            with self.assertRaises(ValueError):
                model(bad_c, bad_b)
        with self.assertRaises(TypeError):
            model(c.float(), b)
        with self.assertRaises(ValueError):
            layer(a, -d, r)(c, b)
        for idx in (-1, 2**32, 2):
            model.col_idx[0] = idx
            with self.assertRaises(ValueError):
                model(c, b)


def load_tests(loader, tests, ignore):
    tests.addTests(doctest.DocTestSuite(jkopt.layer))
    return tests
