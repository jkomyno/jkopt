"""Tensor-only boundaries for Dynamo and AOTAutograd.

Each invocation owns its solver. The graph carries the primal and dual solution
to the adjoint without capturing native handles or data-dependent iterations.
"""

import math

import torch
from torch import Tensor

from ._cpu import solve_pair
from ._device import _Operator, gradients


def _pair(ptr, cols, values, d, r, costs, targets, tolerance, factorize):
    if not costs.is_cuda and not factorize:
        return solve_pair(ptr, cols, values, d, r, costs, targets, tolerance)
    op = _Operator.prepare(ptr, cols, values, d, r)
    if factorize:
        op = op.factorized()
    return op.solve(costs, targets, tolerance)


@torch.library.custom_op("jkopt::solve", mutates_args=())
def solve(
    ptr: Tensor,
    cols: Tensor,
    values: Tensor,
    d: Tensor,
    r: Tensor,
    costs: Tensor,
    targets: Tensor,
    tolerance: float,
    factorize: bool,
) -> tuple[Tensor, Tensor]:
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be finite and positive")
    x, y = _pair(ptr, cols, values, d, r, costs, targets, tolerance, factorize)
    if not torch.isfinite(x.to(costs.dtype)).all():
        raise RuntimeError("quadratic layer solution exceeds output range")
    return x.contiguous(), y.contiguous()


@solve.register_fake
def _fake_solve(ptr, cols, values, d, r, costs, targets, tolerance, factorize):
    return (
        costs.new_empty(costs.shape, dtype=torch.float64),
        targets.new_empty(targets.shape, dtype=torch.float64),
    )


@torch.library.custom_op("jkopt::adjoint", mutates_args=())
def _adjoint(
    ptr: Tensor,
    cols: Tensor,
    values: Tensor,
    d: Tensor,
    r: Tensor,
    x: Tensor,
    y: Tensor,
    upstream: Tensor,
    tolerance: float,
    factorize: bool,
    needed: list[bool],
) -> list[Tensor]:
    w, v = _pair(
        ptr, cols, values, d, r, upstream, torch.zeros_like(y), tolerance, factorize
    )
    rows = (
        torch.repeat_interleave(ptr.long().diff(), output_size=cols.numel())
        if needed[0]
        else None
    )
    result = gradients(rows, cols, x, y, w, v, needed, d.dtype)
    return [g.contiguous() for g in result if g is not None]


@_adjoint.register_fake
def _fake_adjoint(
    ptr, cols, values, d, r, x, y, upstream, tolerance, factorize, needed
):
    return [
        d.new_empty(t.shape)
        for t, need in zip((values, d, r, x, y), needed, strict=True)
        if need
    ]


def _setup(ctx, inputs, output):
    *tensors, ctx.tolerance, ctx.factorize = inputs
    ctx.mark_non_differentiable(output[1])
    ctx.set_materialize_grads(False)
    ctx.save_for_backward(*tensors, *output)


def _backward(ctx, upstream, _dual_grad):
    ptr, cols, values, d, r, _, _, x, y = ctx.saved_tensors
    needed = list(ctx.needs_input_grad[2:7])
    grads = iter(
        _adjoint(
            ptr,
            cols,
            values,
            d,
            r,
            x,
            y,
            upstream,
            ctx.tolerance,
            ctx.factorize,
            needed,
        )
    )
    return None, None, *(next(grads) if need else None for need in needed), None, None


solve.register_autograd(_backward, setup_context=_setup)
