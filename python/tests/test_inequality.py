"""Compare independently planted active sets with batched inequality solves."""

import os
import random
import unittest
from unittest.mock import patch

import torch
from jkopt import QuadraticLayer, _inequality
from torch.testing import assert_close


def planted(seed, device):
    rng = random.Random(seed)
    gen = torch.Generator().manual_seed(seed)
    n, batch = rng.randint(2, 7), rng.randint(2, 6)
    m = 2 * n + 2

    def rand(*shape):
        return torch.rand(*shape, generator=gen, dtype=torch.float64)

    # Pairs of opposite bounds in a diagonally dominant rotated basis.
    # Leave one coordinate free for the equality. Include a soft row too.
    a = torch.eye(n) + (rand(n, n) - 0.5) / n
    a = torch.cat((a, -a, a.sum(0, keepdim=True), rand(1, n)))
    upper = torch.arange(m) < 2 * n
    d, r = 0.5 + rand(n), a.new_zeros(m)
    r[-1] = 0.5
    active = (~upper).expand(batch, m).clone()
    for k in range(1, batch):
        for j in rng.sample(range(n), rng.randrange(1, n)):
            active[k, j + rng.choice((0, n))] = True
    x = 2 * rand(batch, n) - 1
    y = torch.where(active, -0.25 - rand(batch, m), 0.0)
    c = y @ a - d * x
    b = x @ a.T + y * r + (~active) * (0.1 + rand(batch, m))
    upstream = rand(batch, n) - 0.5
    inputs = tuple(t.requires_grad_() for t in (c, b, a.flatten(), d, r))
    # Solve on the *known* binding rows via an independent dense saddle system.
    reference = []
    for k, keep in enumerate(active):
        sub = inputs[2].view(m, n)[keep]
        diag = r.masked_fill(upper, 0)[keep]
        system = torch.cat(
            (torch.cat((d.diag(), -sub.T), 1), torch.cat((sub, diag.diag()), 1))
        )
        reference.append(torch.linalg.solve(system, torch.cat((-c[k], b[k, keep])))[:n])
    expected = torch.stack(reference)
    assert_close(expected, x)
    grads = torch.autograd.grad(expected, inputs, upstream)

    variables = tuple(t.detach().to(device).requires_grad_() for t in inputs)
    c, b, values, d, r = variables
    layer = QuadraticLayer(
        torch.arange(m + 1, device=device) * n,
        torch.arange(n, device=device).repeat(m),
        values,
        d,
        r,
        inequalities=upper.to(device),
    )
    result = layer(c, b)
    assert_close(result, x.to(device), atol=1e-8, rtol=1e-8)
    actual = torch.autograd.grad(result, variables, upstream.to(device))
    for got, ref in zip(actual, grads, strict=True):
        assert_close(got, ref.to(device), atol=1e-8, rtol=1e-8)


class InequalityTests(unittest.TestCase):
    def test_release_redundant_bound(self):
        # x0 + x1 >= 1.25 is initially the most violated normalized row.
        # The two individual lower bounds make it slack at the optimum.
        model = QuadraticLayer(
            torch.tensor([0, 2, 3, 4]),
            torch.tensor([0, 1, 0, 1]),
            -torch.ones(4),
            torch.ones(2),
            torch.zeros(3),
            inequalities=torch.ones(3, dtype=torch.bool),
        )
        b = torch.tensor([[-1.25, -0.8, -0.8]], requires_grad=True)
        x = model(torch.zeros(1, 2), b)
        assert_close(x, torch.tensor([[0.8, 0.8]]))
        x.sum().backward()
        assert_close(b.grad, torch.tensor([[0.0, -1.0, -1.0]]))

    def test_dependent_trial_in_heterogeneous_batch(self):
        # Both upper bounds initially bind in the last sample. Regularizing
        # their singular system leaves both multipliers negative, so single
        # pivots must recover just the tighter bound. Other samples finish
        # earlier, with zero or one binding row.
        c = torch.tensor(
            [[0.0], [-2.0], [-2.0]], dtype=torch.double, requires_grad=True
        )
        b = c.new_tensor([[1, 2], [3, 1], [1, 1 + 1e-10]], requires_grad=True)
        layer = QuadraticLayer(
            torch.arange(3),
            torch.tensor([0, 0]),
            c.new_ones(2),
            c.new_ones(1),
            c.new_zeros(2),
            inequalities=torch.ones(2, dtype=torch.bool),
            tolerance=1e-12,
        )
        x = layer(c, b)
        assert_close(x, c.new_tensor([[0], [1], [1]]))
        dc, db = torch.autograd.grad(x.sum(), (c, b))
        assert_close(dc, c.new_tensor([[-1], [0], [0]]))
        assert_close(db, c.new_tensor([[0, 0], [0, 1], [1, 0]]))

    def test_mixed_fuzz(self):
        start = int(os.getenv("JKOPT_FUZZ_SEED", "0"))
        count = int(os.getenv("JKOPT_FUZZ_CASES", "48"))
        for seed in range(start, start + count):
            with self.subTest(seed=seed):
                planted(seed, "cpu")

    @unittest.skipUnless(torch.cuda.is_available(), "requires CUDA")
    def test_mixed_cuda(self):
        with torch.cuda.stream(torch.cuda.Stream()):
            for seed in range(48):
                with self.subTest(seed=seed):
                    planted(seed, "cuda")

    def test_partial_fused_retry(self):
        # Simulate a failed pivot and a false success. Only those two samples
        # should restart, even when the initial answer looks finite.
        c = torch.tensor([[-3.0], [1.0], [-4.0]], requires_grad=True)
        b = torch.ones_like(c, requires_grad=True)
        layer = QuadraticLayer(
            torch.arange(2),
            torch.tensor([0]),
            c.new_ones(1),
            c.new_ones(1),
            c.new_zeros(1),
            inequalities=torch.tensor([True]),
        )

        def candidate(normal, rhs, upper, threshold, working):
            mask = torch.tensor([[True], [False], [True]])
            dual = (rhs * mask).clone()
            dual[2] = 0
            return dual, mask, torch.tensor([False, True, False])

        with (
            patch.object(_inequality, "_fused_duals", candidate),
            patch.object(
                _inequality, "_torch_duals", wraps=_inequality._torch_duals
            ) as retry,
        ):
            x = layer(c, b)
            dc, db = torch.autograd.grad(x.sum(), (c, b))
        assert_close(x, c.new_tensor([[1], [-1], [1]]))
        assert_close(dc, c.new_tensor([[0], [-1], [0]]))
        assert_close(db, c.new_tensor([[1], [0], [1]]))
        self.assertEqual([len(call.args[1]) for call in retry.call_args_list], [2, 2])

    @unittest.skipUnless(torch.cuda.is_available(), "requires CUDA")
    def test_fused_cuda(self):
        with torch.cuda.stream(torch.cuda.Stream()):
            for m in (33, 64):
                h = torch.eye(m, device="cuda", dtype=torch.double)
                rhs = (
                    torch.linspace(-1, 1, 3 * m, device="cuda", dtype=h.dtype)
                    .view(m, 3)
                    .T
                )
                upper = torch.ones(2 * m, device="cuda", dtype=torch.bool)[::2]
                upper[0] = False
                threshold = torch.full_like(rhs, 1e-10)
                result = _inequality._fused_duals(h, rhs, upper, threshold, None)
                if result is None:
                    self.skipTest("requires supported NVIDIA hardware and Triton")
                z, active, failed = result
                self.assertFalse(failed.any())
                assert_close(active, ~upper | (rhs < -threshold))
                assert_close(z, rhs * active)
                w, mask, failed = _inequality._fused_duals(
                    h, -rhs, upper, threshold, active
                )
                self.assertFalse(failed.any())
                assert_close(mask, active)
                assert_close(w, -rhs * active)

            # Duplicate required rows must request recovery.
            _, _, failed = _inequality._fused_duals(
                h.new_ones(2, 2),
                h.new_ones(1, 2),
                upper[:2],
                threshold[:1, :2],
                torch.ones(1, 2, device="cuda", dtype=torch.bool),
            )
            self.assertTrue(failed.all())

    def test_box_gradcheck(self):
        def solve(c, b, a, d):
            layer = QuadraticLayer(
                torch.arange(3),
                torch.tensor([0, 0]),
                a,
                d,
                c.new_zeros(2),
                inequalities=torch.ones(2, dtype=torch.bool),
            )
            return layer(c, b)

        c = torch.tensor([[-2.0], [0.1], [3.0]], dtype=torch.double)
        inputs = (c, c.new_ones(3, 2), c.new_tensor([1, -1]), c.new_ones(1))
        self.assertTrue(
            torch.autograd.gradcheck(solve, tuple(t.requires_grad_() for t in inputs))
        )

    def test_boundary_and_infeasibility(self):
        model = QuadraticLayer(
            torch.arange(3),
            torch.tensor([0, 0]),
            torch.tensor([1.0, -1.0]),
            torch.ones(1),
            torch.zeros(2),
            inequalities=torch.tensor([True, True]),
        )
        c = torch.tensor([[-1.0]], requires_grad=True)
        x = model(c, torch.ones(1, 2))
        assert_close(x, -c)
        with self.assertRaisesRegex(RuntimeError, "boundary"):
            x.sum().backward()
        with self.assertRaises(RuntimeError):
            model(c, -torch.ones(1, 2))
        with self.assertRaises(ValueError):
            model.fixed()
        model.compliance.fill_(1)
        with self.assertRaisesRegex(ValueError, "zero compliance"):
            model(c, torch.ones(1, 2))
