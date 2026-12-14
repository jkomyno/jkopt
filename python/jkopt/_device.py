"""Sparse batched PCG and implicit adjoints in PyTorch-owned device storage."""

import math
from typing import NamedTuple

import torch
from torch import Tensor


def _check_rank(rows, cols, values, hard, n):
    # A private nonzero column per hard row certifies independence cheaply.
    present = hard[rows] & (values != 0)
    counts = cols.new_zeros(n).index_add_(0, cols, present.long())
    private = present & (counts[cols] == 1)
    anchored = rows.new_zeros(hard.numel()).index_add_(0, rows, private.long())
    if (hard & (anchored == 0)).any():
        # Limit dense scratch to small ambiguous systems. Never certify rank
        # by convergence on one RHS, which can hide dependent equalities.
        k = int(hard.sum())
        if k > n or k * n > 2**21:
            raise ValueError("could not certify independence of hard equality rows")
        matrix = values.new_zeros(k, n)
        idx = hard[rows]
        matrix[hard.cumsum(0)[rows[idx]] - 1, cols[idx]] = values[idx]
        scale = matrix.abs().amax(1, keepdim=True)
        if (scale == 0).any() or torch.linalg.matrix_rank(
            matrix / scale, rtol=1e-12
        ) < k:
            raise ValueError("dependent hard equality rows")


def _tiles(nnz, batch):
    # Bound the transient [nonzeros, batch] gathers, including for the VJP.
    step = max(1, (1 << 20) // batch)
    for start in range(0, nnz, step):
        yield slice(start, start + step)


class _Operator(NamedTuple):
    rows: Tensor
    cols: Tensor
    values: Tensor
    weights: Tensor
    compliance: Tensor
    inverse: Tensor
    matrix: Tensor | None = None
    factor: Tensor | None = None

    @classmethod
    def prepare(cls, ptr, cols, values, d, r, inequalities=None):
        m, n, nnz = r.numel(), d.numel(), values.numel()
        if not m or not n or ptr.numel() != m + 1 or cols.numel() != nnz:
            raise ValueError("invalid quadratic layer dimensions")
        if not (
            (ptr[0] == 0)
            & (ptr[-1] == nnz)
            & (ptr[:-1] <= ptr[1:]).all()
            & ((cols >= 0) & (cols < n)).all()
            & torch.isfinite(values).all()
            & (torch.isfinite(d) & (d > 0)).all()
            & (torch.isfinite(r) & (r >= 0)).all()
        ):
            raise ValueError("invalid CSR indices or quadratic layer coefficients")
        rows = torch.repeat_interleave(ptr.long().diff(), output_size=nnz)
        cols = cols.long()
        if ((rows[:-1] == rows[1:]) & (cols[:-1] >= cols[1:])).any():
            raise ValueError("CSR columns must be strictly increasing in each row")
        values, weights, r = values.double(), d.double().reciprocal(), r.double()
        hard = r == 0
        if inequalities is not None:
            if (inequalities & ~hard).any():
                raise ValueError("inequality rows require zero compliance")
            hard = hard & ~inequalities
        _check_rank(rows, cols, values, hard, n)
        diag = r.index_add(0, rows, values.square() * weights[cols])
        if inequalities is not None:
            # A zero inequality row may be strictly slack.
            diag = torch.where(inequalities & (diag == 0), 1.0, diag)
        inverse = diag.reciprocal()
        if not (
            torch.isfinite(weights).all()
            & (torch.isfinite(inverse) & (inverse > 0)).all()
        ):
            raise ValueError("invalid quadratic layer preconditioner")
        return cls(rows, cols, values, weights, r, inverse)

    def dense_system(self):
        a = self.values.new_zeros(self.compliance.numel(), self.weights.numel())
        a[self.rows, self.cols] = self.values
        normal = (a * self.weights) @ a.T
        normal.diagonal().add_(self.compliance)
        return a, normal

    def factorized(self):
        a, normal = self.dense_system()
        factor, info = torch.linalg.cholesky_ex(normal)
        # An ill-conditioned normal matrix may lose definiteness in f64.
        if info != 0:
            return self
        return self._replace(matrix=a, factor=factor)

    def mul(self, x, transpose=False):
        # Variables/rows first, independent samples in the inner dimension.
        src, dst, size = self.cols, self.rows, self.compliance.numel()
        if transpose:
            src, dst, size = dst, src, self.weights.numel()
        out = x.new_zeros(size, x.shape[1])
        for t in _tiles(src.numel(), x.shape[1]):
            terms = x.index_select(0, src[t]) * self.values[t, None]
            out.index_add_(0, dst[t], terms)
        return out

    def solve(self, costs, targets, tolerance):
        c, b = costs.T.double(), targets.T.double()
        if not (torch.isfinite(c).all() & torch.isfinite(b).all()):
            raise ValueError("nonfinite quadratic layer input")
        weights, r, inv = (
            self.weights[:, None],
            self.compliance[:, None],
            self.inverse[:, None],
        )
        if self.factor is None:
            y = b.new_zeros(b.shape)
        else:
            # Reuse the same factor for every RHS and the implicit adjoint.
            rhs = b + self.matrix @ (weights * c)
            y = torch.cholesky_solve(rhs, self.factor)
            x = weights * (self.matrix.T @ y - c)
            residual = b - r * y - self.matrix @ x
            if (
                torch.isfinite(x).all()
                & (residual.abs() <= tolerance * (1 + b.abs())).all()
            ):
                return x.T, y.T
            # Recheck using sparse products and refine from the computed y.
            if not torch.isfinite(y).all():
                y = b.new_zeros(b.shape)
        best, stalls = math.inf, 0
        steps = min(8, b.shape[0])
        while True:
            x = weights * (self.mul(y, transpose=True) - c)
            residual = b - r * y - self.mul(x)
            error = (residual.abs() / (1 + b.abs())).amax(0)
            worst = float(error.max())
            if not math.isfinite(worst):
                raise RuntimeError("nonfinite quadratic layer residual")
            if worst <= tolerance:
                return x.T, y.T
            if worst < 0.99 * best:
                best, stalls = worst, 0
            else:
                stalls += 1
                if stalls >= 8:
                    raise RuntimeError("quadratic layer failed numerical verification")

            # Independent Jacobi PCG lanes. Check the original equations after
            # each block, without a device-to-host scalar read per iteration.
            residual = torch.where(error > tolerance, residual, 0.0)
            p = inv * residual
            rho = (p * residual).sum(0)
            threshold = rho * min(1e-2, max(1e-14, tolerance * 0.1)) ** 2
            for _ in range(steps):
                q = self.mul(weights * self.mul(p, transpose=True)) + r * p
                dot = (p * q).sum(0)
                active = (rho > threshold) & (dot > 0)
                alpha = torch.where(active, rho / dot, 0.0)
                y.addcmul_(p, alpha)
                residual.addcmul_(q, alpha, value=-1)
                z = inv * residual
                new = (residual * z).sum(0)
                p = torch.where(active & (new > threshold), z + (new / rho) * p, 0.0)
                rho = new
            steps = min(steps * 2, 64, b.shape[0])


def _value_gradient(rows, cols, x, y, w, v):
    result = x.new_empty(cols.shape)
    for t in _tiles(result.numel(), x.shape[0]):
        i, j = rows[t], cols[t]
        result[t] = -(y[:, i] * w[:, j] + v[:, i] * x[:, j]).sum(0)
    return result


def gradients(rows, cols, x, y, w, v, needed, dtype, upper=None):
    # Only the equations for the active rows contribute. Inactive
    # multipliers and their adjoints are zero by construction.
    da, dd, dr, dc, db = needed
    compliance = -(v * y).sum(0) if dr else None
    if dr and upper is not None:
        compliance = compliance.masked_fill(upper, 0)
    grads = (
        _value_gradient(rows, cols, x, y, w, v) if da else None,
        (w * x).sum(0) if dd else None,
        compliance,
        w if dc else None,
        v if db else None,
    )
    outputs = tuple(g.to(dtype) if g is not None else None for g in grads)
    if not torch.stack(
        [torch.isfinite(g).all() for g in outputs if g is not None]
    ).all():
        raise RuntimeError("nonfinite quadratic layer gradient")
    return outputs


def solve_adjoint(solve, costs, targets):
    """Solve near unit size so the stopping test is relative to the upstream.

    The test has an absolute part, which a small upstream would pass with no
    iterations. Powers of two scale exactly.
    """
    c, b = costs.double(), targets.double()
    size = torch.maximum(c.abs().amax(1), b.abs().amax(1))[:, None]
    scale = torch.ldexp(torch.ones_like(size), torch.frexp(size).exponent - 1)
    x, y, *state = solve(c / scale, b / scale)
    return x * scale, y * scale, *state


class _Pair(torch.autograd.Function):
    """Differentiate both outputs of a solve on a fixed active set.

    The symmetric system [-D, A.T; A, R] maps (x, y) to (c, b).
    Its transpose solve therefore uses the same operator, including
    nonzero dual upstreams. No solver iterations enter the autograd graph.
    """

    @staticmethod
    def forward(ctx, solve, rows, cols, upper, a, d, r, c, b, known):
        x, y = solve_adjoint(solve, c, b) if known is None else known
        ctx.solve = solve
        ctx.save_for_backward(rows, cols, upper, a, d, r, x, y)
        return x, y

    @staticmethod
    def backward(ctx, gx, gy):
        rows, cols, upper, a, d, r, x, y = ctx.saved_tensors
        w, v = _Pair.apply(ctx.solve, rows, cols, upper, a, d, r, gx, gy, None)
        grads = gradients(
            rows, cols, x, y, w, v, ctx.needs_input_grad[4:9], a.dtype, upper
        )
        return None, None, None, None, *grads, None


def higher_gradients(solve, rows, cols, inputs, x, y, upstream, needed, upper=None):
    """Reattach the saved primal and dual when create_graph=True."""
    a, d, r, c, b = inputs
    shared = solve, rows, cols, upper, a.double(), d.double(), r.double()
    x, y = _Pair.apply(*shared, c.double(), b.double(), (x.detach(), y.detach()))
    w, v = _Pair.apply(*shared, upstream.double(), torch.zeros_like(y), None)
    return gradients(rows, cols, x, y, w, v, needed, a.dtype, upper)


class DeviceSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx, op, ptr, cols, values, d, r, costs, targets, tolerance):
        if not math.isfinite(tolerance) or tolerance <= 0:
            raise ValueError("tolerance must be finite and positive")
        if op is None:
            op = _Operator.prepare(ptr, cols, values, d, r)
        x, y = op.solve(costs, targets, tolerance)
        result = x.to(costs.dtype)
        if not torch.isfinite(result).all():
            raise RuntimeError("quadratic layer result exceeds output range")
        # Keep original version counters even when computation promoted to double.
        ctx.save_for_backward(ptr, cols, values, d, r, costs, targets, x, y, *op)
        ctx.tolerance = tolerance
        return result

    @staticmethod
    def backward(ctx, upstream):
        # Reading saved_tensors checks the seven original tensor versions.
        x, y, *saved = ctx.saved_tensors[7:]
        op = _Operator(*saved)
        if torch.is_grad_enabled():
            tolerance = ctx.tolerance
            grads = higher_gradients(
                lambda c, b: op.solve(c, b, tolerance),
                op.rows,
                op.cols,
                ctx.saved_tensors[2:7],
                x,
                y,
                upstream,
                ctx.needs_input_grad[3:8],
            )
            return None, None, None, *grads, None

        w, v = solve_adjoint(
            lambda c, b: op.solve(c, b, ctx.tolerance), upstream, torch.zeros_like(y)
        )
        grads = gradients(
            op.rows, op.cols, x, y, w, v, ctx.needs_input_grad[3:8], upstream.dtype
        )
        return None, None, None, *grads, None
