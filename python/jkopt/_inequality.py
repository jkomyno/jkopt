"""Batched dual active sets for diagonal QPs with mixed constraint rows."""

import math
import subprocess

import torch

from ._device import _Operator, gradients, higher_gradients, solve_adjoint


def _restricted(normal, rhs, active):
    """Solve on each sample's working set. Inactive multipliers stay zero."""
    # Pack each working set to the largest active count in this batch.
    # Shorter sets get identity padding with zero right-hand sides.
    k = int(active.sum(1).max())
    if k == 0:
        return torch.zeros_like(rhs), active.any(1)
    if k < normal.shape[0]:
        # Keep the same row order when backward regroups the samples.
        order = torch.arange(len(normal), device=rhs.device) + (~active) * len(normal)
        idx = order.topk(k, dim=1, largest=False).indices
        system = normal[idx.unsqueeze(2), idx.unsqueeze(1)]
        keep = active.gather(1, idx)
        system *= keep.unsqueeze(1) & keep.unsqueeze(2)
        b = rhs.gather(1, idx.expand(len(rhs), -1))
    else:
        keep = active
        b = rhs
        system = normal * (active.unsqueeze(1) & active.unsqueeze(2))
    system.diagonal(dim1=1, dim2=2).add_(~keep)
    factor, info = torch.linalg.cholesky_ex(system)
    bad = (info != 0) | (factor.diagonal(dim1=1, dim2=2).amin(1) < 1e-7)
    if bad.any():
        # A new bound may conflict with a previous bound. A regularized
        # direction can release it, but never accept this as the solution.
        system.diagonal(dim1=1, dim2=2).add_(bad[:, None] * 1e-8)
        factor = torch.linalg.cholesky(system)
    if len(active) == 1:
        # The initial equality-only set is shared across the entire batch.
        z = torch.cholesky_solve((b * keep).T, factor[0]).T
    else:
        tmp = torch.linalg.solve_triangular(
            factor, (b * keep).unsqueeze(2), upper=False
        )
        z = torch.linalg.solve_triangular(factor.mT, tmp, upper=True).squeeze(2)
    if k < normal.shape[0]:
        z = torch.zeros_like(rhs).scatter_(1, idx.expand(len(rhs), -1), z)
    return z, bad


def _pivot_search(normal, rhs, upper, threshold):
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


def _search(normal, rhs, upper, threshold):
    # Try simultaneous changes first. An unchanged mask certifies both
    # dual signs and primal slacks only for an unregularized solve.
    initial = (~upper)[None, :]
    z, singular = _restricted(normal, rhs, initial)
    if singular.any():
        raise RuntimeError("dependent equality working set")
    violated = upper & (rhs - z @ normal.T < -threshold)
    pending = violated.any(1).nonzero().flatten()
    active = initial | violated
    for _ in range(6):
        if not len(pending):
            return z, active
        mask = active[pending]
        sub = rhs[pending]
        trial, singular = _restricted(normal, sub, mask)
        drop = mask & upper & (trial > 0)
        add = ~mask & (sub - trial @ normal.T < -threshold[pending])
        z[pending] = trial
        active[pending] = (mask & ~drop) | add
        pending = pending[singular | (drop | add).any(1)]

    # Simultaneous changes can cycle or select dependent rows. Restart
    # only unresolved samples from a dual-feasible point using single pivots.
    if len(pending):
        z[pending], active[pending] = _pivot_search(
            normal, rhs[pending], upper, threshold[pending]
        )
    return z, active


def _torch_duals(normal, rhs, upper, threshold, working):
    # Bound the workspace for distinct factorizations across samples.
    size = max(1, 2**20 // normal.numel())
    duals, sets = [], []
    for start in range(0, len(rhs), size):
        part = slice(start, start + size)
        if working is None:
            z, active = _search(normal, rhs[part], upper, threshold[part])
        else:
            active = working[part]
            mask = active[:1] if (active == active[:1]).all() else active
            z, singular = _restricted(normal, rhs[part], mask)
            if singular.any():
                raise RuntimeError("singular inequality adjoint")
        duals.append(z)
        sets.append(active)
    return torch.cat(duals), torch.cat(sets)


def _fused_duals(normal, rhs, upper, threshold, working):
    # Triton is optional. Larger systems still use packed Cholesky solves.
    m = len(normal)
    if (
        not rhs.is_cuda
        or not torch.version.cuda
        or not 2 <= m <= 64
        or rhs.numel() >= 2**31
    ):
        return None
    if torch.cuda.get_device_capability(rhs.device)[0] < 8:
        return None
    try:
        import triton
    except ImportError:
        return None
    if tuple(map(int, triton.__version__.split(".")[:2])) < (3, 5):
        return None
    from ._pivot import pivot_kernel

    z = torch.empty(rhs.shape, device=rhs.device, dtype=rhs.dtype)
    active = torch.empty_like(z, dtype=torch.bool)
    failed = active.new_empty(len(rhs))
    try:
        with torch.cuda.device(rhs.device):
            pivot_kernel[(len(rhs),)](
                normal.contiguous(),
                rhs.contiguous(),
                upper.contiguous(),
                threshold.contiguous(),
                active if working is None else working.contiguous(),
                z,
                active,
                failed,
                m,
                triton.next_power_of_2(m),
                working is not None,
                num_warps=4 if m > 16 else 1,
            )
    except (triton.TritonError, subprocess.CalledProcessError):
        # Compilation or resource limits can vary by toolchain and GPU.
        return None
    except RuntimeError as exc:
        if "Failed to find C compiler" not in str(exc):
            raise
        return None
    return z, active, failed


def _solve(op, upper, c, b, tolerance, working=None):
    a, normal = op.dense_system()
    scale = op.inverse.sqrt()
    normal = scale[:, None] * normal * scale
    rhs = (b + (c * op.weights) @ a.T) * scale
    threshold = tolerance * (1 + b.abs())
    if not (torch.isfinite(rhs).all() & torch.isfinite(normal).all()):
        raise ValueError("nonfinite inequality system")

    scaled = threshold * scale
    fused = _fused_duals(normal, rhs, upper, scaled, working)
    if fused is None:
        z, active = _torch_duals(normal, rhs, upper, scaled, working)
    else:
        z, active, failed = fused

    # Verify in original coordinates even for apparently successful pivots.
    # A failed or inaccurate fused lane gets one checked Cholesky retry.
    while True:
        y = z * scale
        x = (y @ a - c) * op.weights
        slack = b - x @ a.T - y * op.compliance
        valid = torch.isfinite(x).all(1) & torch.isfinite(y).all(1)
        valid &= (~active | (slack.abs() <= threshold)).all(1)
        if working is None:
            valid &= (active | (slack >= -threshold)).all(1)
            valid &= (~upper | (y <= 0)).all(1)
        elif fused is not None:
            valid &= (active == working).all(1)
        if fused is not None:
            valid &= ~failed & (active | (z == 0)).all(1)
            if working is None:
                valid &= (upper | active).all(1)
        if valid.all():
            break
        if fused is None:
            raise RuntimeError("inequality solve failed numerical verification")
        retry = (~valid).nonzero().flatten()
        z[retry], active[retry] = _torch_duals(
            normal,
            rhs[retry],
            upper,
            scaled[retry],
            None if working is None else working[retry],
        )
        fused = None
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
    def backward(ctx, upstream):
        upper, x, y, active, ambiguous, *saved = ctx.saved_tensors[7:]
        if ambiguous.any():
            raise RuntimeError(
                "ambiguous inequality gradient at an active-set boundary"
            )
        op = _Operator(*saved)
        needed = ctx.needs_input_grad[2:5] + ctx.needs_input_grad[6:8]
        if torch.is_grad_enabled():
            tolerance = ctx.tolerance
            da, dd, dr, dc, db = higher_gradients(
                lambda c, b: _solve(op, upper, c, b, tolerance, active)[:2],
                op.rows,
                op.cols,
                ctx.saved_tensors[2:7],
                x,
                y,
                upstream,
                needed,
                upper,
            )
            return None, None, da, dd, dr, None, dc, db, None

        w, v, _, _ = solve_adjoint(
            lambda c, b: _solve(op, upper, c, b, ctx.tolerance, active),
            upstream,
            torch.zeros_like(y),
        )
        da, dd, dr, dc, db = gradients(
            op.rows, op.cols, x, y, w, v, needed, upstream.dtype, upper
        )
        return None, None, da, dd, dr, None, dc, db, None
