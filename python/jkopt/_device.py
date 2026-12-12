"""Sparse batched PCG and implicit adjoints in PyTorch-owned device storage."""

import math
from typing import NamedTuple

import torch
from torch import Tensor
from torch.autograd.function import once_differentiable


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

    @classmethod
    def prepare(cls, ptr, cols, values, d, r):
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
        _check_rank(rows, cols, values, r == 0, n)
        diag = r.index_add(0, rows, values.square() * weights[cols])
        inverse = diag.reciprocal()
        if not (
            torch.isfinite(weights).all()
            & (torch.isfinite(inverse) & (inverse > 0)).all()
        ):
            raise ValueError("invalid quadratic layer preconditioner")
        return cls(rows, cols, values, weights, r, inverse)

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
        y = b.new_zeros(b.shape)
        weights, r, inv = (
            self.weights[:, None],
            self.compliance[:, None],
            self.inverse[:, None],
        )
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

    def value_gradient(self, x, y, w, v):
        result = torch.empty_like(self.values)
        for t in _tiles(result.numel(), x.shape[0]):
            i, j = self.rows[t], self.cols[t]
            result[t] = -(y[:, i] * w[:, j] + v[:, i] * x[:, j]).sum(0)
        return result


class DeviceSolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx, ptr, cols, values, d, r, costs, targets, tolerance):
        if not math.isfinite(tolerance) or tolerance <= 0:
            raise ValueError("tolerance must be finite and positive")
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
    @once_differentiable
    def backward(ctx, upstream):
        *_, x, y, rows, cols, values, weights, compliance, inv = ctx.saved_tensors
        op = _Operator(rows, cols, values, weights, compliance, inv)
        w, v = op.solve(upstream, torch.zeros_like(y), ctx.tolerance)
        _, _, da, dd, dr, dc, db, _ = ctx.needs_input_grad
        grads = (
            op.value_gradient(x, y, w, v) if da else None,
            (w * x).sum(0) if dd else None,
            -(v * y).sum(0) if dr else None,
            w if dc else None,
            v if db else None,
        )
        outputs = tuple(g.to(upstream.dtype) if g is not None else None for g in grads)
        if not torch.stack(
            [torch.isfinite(g).all() for g in outputs if g is not None]
        ).all():
            raise RuntimeError("nonfinite quadratic layer gradient")
        return None, None, *outputs, None
