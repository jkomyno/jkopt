"""Batched dual active sets for diagonal QPs with mixed constraint rows."""

import math

import torch
from torch.autograd.function import once_differentiable

from ._device import _Operator


def _restricted(normal, rhs, active):
    """Solve on each sample's working set. Inactive multipliers stay zero."""
    system = normal * (active.unsqueeze(1) & active.unsqueeze(2))
    system.diagonal(dim1=1, dim2=2).add_(~active)
    factor, info = torch.linalg.cholesky_ex(system)
    bad = (info != 0) | (factor.diagonal(dim1=1, dim2=2).amin(1) < 1e-7)
    if bad.any():
        # A new bound may conflict with a previous bound. A regularized
        # direction can release it, but never accept this as the solution.
        system.diagonal(dim1=1, dim2=2).add_(bad[:, None] * 1e-8)
        factor = torch.linalg.cholesky(system)
    z = torch.cholesky_solve((rhs * active).unsqueeze(2), factor).squeeze(2)
    return z, bad


def _search(normal, rhs, upper, threshold):
    # With y = scale * z, minimize 1/2 z' normal z - rhs' z. Upper
    # constraints require z <= 0. Unmarked multipliers are unrestricted.
    m = rhs.shape[1]
    indices = torch.arange(m, device=rhs.device)
    active = (~upper).expand_as(rhs)
    z = torch.zeros_like(rhs)
    for _ in range(8 * m + 8):
        trial, singular = _restricted(normal, rhs, active)
        # Walk toward the restricted optimum until the first multiplier
        # hits zero. Drop that row before considering a new constraint.
        leaving = active & upper & (trial > 0)
        ratio = torch.where(leaving, -z / (trial - z), torch.inf)
        step, drop = ratio.min(1, keepdim=True)
        blocked = step.isfinite()
        drop_mask = blocked & (indices == drop)
        z = torch.where(blocked, z + step.clamp(0, 1) * (trial - z), trial)
        z = torch.where(drop_mask, 0.0, z)
        if (singular & ~blocked.squeeze(1)).any():
            raise RuntimeError("infeasible or dependent inequality working set")

        # The negative dual gradient is the scaled primal slack.
        slack = rhs - z @ normal.T
        violated = ~active & (slack < -threshold)
        add = slack.masked_fill(~violated, torch.inf).argmin(1, keepdim=True)
        add_mask = ~blocked & violated & (indices == add)
        if not (blocked | add_mask.any(1, keepdim=True)).any():
            return z, active
        active = (active & ~drop_mask) | add_mask
    raise RuntimeError("inequality active-set iteration limit reached")


def _solve(op, upper, c, b, tolerance, working=None):
    a, normal = op.dense_system()
    scale = op.inverse.sqrt()
    normal = scale[:, None] * normal * scale
    rhs = (b + (c * op.weights) @ a.T) * scale
    threshold = tolerance * (1 + b.abs())
    if not (torch.isfinite(rhs).all() & torch.isfinite(normal).all()):
        raise ValueError("nonfinite inequality system")

    # Bound the workspace for distinct factorizations across samples.
    size = max(1, 2**20 // normal.numel())
    duals, sets = [], []
    for start in range(0, len(c), size):
        part = slice(start, start + size)
        if working is None:
            z, active = _search(normal, rhs[part], upper, threshold[part] * scale)
        else:
            active = working[part]
            z, singular = _restricted(normal, rhs[part], active)
            if singular.any():
                raise RuntimeError("singular inequality adjoint")
        duals.append(z)
        sets.append(active)
    z, active = torch.cat(duals), torch.cat(sets)
    y = z * scale
    x = (y @ a - c) * op.weights
    slack = b - x @ a.T - y * op.compliance
    valid = torch.isfinite(x).all() & torch.isfinite(y).all()
    valid &= (~active | (slack.abs() <= threshold)).all()
    if working is None:
        valid &= (active | (slack >= -threshold)).all()
        valid &= (~upper | (y <= 0)).all()
    if not valid:
        raise RuntimeError("inequality solve failed numerical verification")
    # A tight row with zero multiplier can have two distinct one-sided VJPs.
    ambiguous = upper & torch.where(
        active, z.abs() <= tolerance * (1 + rhs.abs()), slack.abs() <= threshold
    )
    return x, y, active, ambiguous


class InequalitySolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx, ptr, cols, values, d, r, upper, costs, targets, tolerance):
        if not math.isfinite(tolerance) or tolerance <= 0:
            raise ValueError("tolerance must be finite and positive")
        op = _Operator.prepare(ptr, cols, values, d, r, upper)
        x, y, active, ambiguous = _solve(
            op, upper, costs.double(), targets.double(), tolerance
        )
        output = x.to(costs.dtype)
        if not torch.isfinite(output).all():
            raise RuntimeError("inequality solution exceeds output range")
        ctx.tolerance = tolerance
        ctx.save_for_backward(
            ptr, cols, values, d, r, costs, targets, upper, x, y, active, ambiguous, *op
        )
        return output

    @staticmethod
    @once_differentiable
    def backward(ctx, upstream):
        upper, x, y, active, ambiguous, *saved = ctx.saved_tensors[7:]
        if ambiguous.any():
            raise RuntimeError(
                "ambiguous inequality gradient at an active-set boundary"
            )
        op = _Operator(*saved)
        w, v, _, _ = _solve(
            op, upper, upstream.double(), torch.zeros_like(y), ctx.tolerance, active
        )
        needed = ctx.needs_input_grad[2:5] + ctx.needs_input_grad[6:8]
        da, dd, dr, dc, db = op.gradients(x, y, w, v, needed, upstream.dtype, upper)
        return None, None, da, dd, dr, None, dc, db, None
