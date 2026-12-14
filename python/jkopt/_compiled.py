"""Tensor-only boundaries for Dynamo and AOTAutograd.

Each invocation owns its solver. The graph carries the primal and dual solution
to the adjoint without capturing native handles or data-dependent iterations.
"""

import math
import typing

import torch
from torch import Tensor

from ._cpu import solve_pair
from ._device import _Operator, gradients, higher_gradients, solve_adjoint
from ._inequality import _solve as solve_inequalities

# The PyTorch 2.4 schema parser only recognizes typing.List at runtime.
_TensorList = typing.List[Tensor]  # noqa: UP006
_BoolList = typing.List[bool]  # noqa: UP006


def _run(
    ptr, cols, values, d, r, costs, targets, upper, tolerance, factorize, working=None
):
    if upper is not None:
        op = _Operator.prepare(ptr, cols, values, d, r, upper)
        return solve_inequalities(
            op, upper, costs.double(), targets.double(), tolerance, working
        )
    if not costs.is_cuda and not factorize:
        x, y = solve_pair(ptr, cols, values, d, r, costs, targets, tolerance)
    else:
        op = _Operator.prepare(ptr, cols, values, d, r)
        if factorize:
            op = op.factorized()
        x, y = op.solve(costs, targets, tolerance)
    # Equality solves have no active-set state.
    return x, y, x.new_empty(0, dtype=torch.bool), x.new_empty(0, dtype=torch.bool)


# Inductor can reuse generated callers across installs. Bump both operator
# names together when changing the layout of the saved tensor list.
@torch.library.custom_op("jkopt::quadratic_solve_v1", mutates_args=())
def solve(
    ptr: Tensor,
    cols: Tensor,
    values: Tensor,
    d: Tensor,
    r: Tensor,
    costs: Tensor,
    targets: Tensor,
    upper: Tensor | None,
    tolerance: float,
    factorize: bool,
) -> _TensorList:
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be finite and positive")
    x, y, active, ambiguous = _run(
        ptr, cols, values, d, r, costs, targets, upper, tolerance, factorize
    )
    if not torch.isfinite(x.to(costs.dtype)).all():
        raise RuntimeError("quadratic layer solution exceeds output range")
    # Return independent storage from the opaque op. A clone in setup_context
    # can be optimized away by AOTAutograd, exposing later NumPy writes.
    snapshot = [t.clone() for t in (ptr, cols, values, d, r, upper) if t is not None]
    return [
        x.contiguous(),
        y.contiguous(),
        active.contiguous(),
        ambiguous.contiguous(),
        *snapshot,
    ]


@solve.register_fake
def _fake_solve(ptr, cols, values, d, r, costs, targets, upper, tolerance, factorize):
    mask_shape = targets.shape if upper is not None else (0,)
    return [
        costs.new_empty(costs.shape, dtype=torch.float64),
        targets.new_empty(targets.shape, dtype=torch.float64),
        targets.new_empty(mask_shape, dtype=torch.bool),
        targets.new_empty(mask_shape, dtype=torch.bool),
        *(
            torch.empty_like(t)
            for t in (ptr, cols, values, d, r, upper)
            if t is not None
        ),
    ]


@torch.library.custom_op("jkopt::quadratic_adjoint_v1", mutates_args=())
def _adjoint(
    shared: _TensorList,
    state: _TensorList,
    upper: Tensor | None,
    upstream: Tensor,
    tolerance: float,
    factorize: bool,
    needed: _BoolList,
) -> _TensorList:
    x, y, active, ambiguous, *snapshot = state
    ptr, cols, _, d, _ = snapshot[:5]
    if upper is not None:
        upper = snapshot[5]
    if upper is not None and ambiguous.any():
        raise RuntimeError("ambiguous inequality gradient at an active-set boundary")
    w, v, _, _ = solve_adjoint(
        lambda c, b: _run(
            *snapshot[:5], c, b, upper, tolerance, factorize, active
        ),
        upstream,
        torch.zeros_like(y),
    )
    rows = (
        torch.repeat_interleave(ptr.long().diff(), output_size=cols.numel())
        if needed[0]
        else None
    )
    result = gradients(rows, cols, x, y, w, v, needed, d.dtype, upper)
    return [g.contiguous() for g in result if g is not None]


@_adjoint.register_fake
def _fake_adjoint(shared, state, upper, upstream, tolerance, factorize, needed):
    values, d, r = shared[2:]
    x, y = state[:2]
    return [
        d.new_empty(t.shape)
        for t, need in zip((values, d, r, x, y), needed, strict=True)
        if need
    ]


def _setup(ctx, inputs, output):
    *tensors, ctx.tolerance, ctx.factorize = inputs
    x, *state = output
    ctx.mark_non_differentiable(*state)
    ctx.set_materialize_grads(False)
    # Retain original inputs for PyTorch's version checks.
    ctx.save_for_backward(*tensors, x, *state)


def _backward(ctx, output_grads):
    upstream = output_grads[0]
    saved = ctx.saved_tensors
    shared, upper, state = list(saved[:5]), saved[7], list(saved[8:])
    needed = list(ctx.needs_input_grad[2:7])
    if torch.is_grad_enabled():
        # Dynamo can capture the forward while autograd builds a differentiable
        # backward. Reuse the exact face and coefficient snapshot of this call.
        x, y, active, ambiguous, *snapshot = state
        ptr, cols = snapshot[:2]
        mask = snapshot[5] if upper is not None else None
        if mask is not None and ambiguous.any():
            raise RuntimeError(
                "ambiguous inequality gradient at an active-set boundary"
            )
        rows = torch.repeat_interleave(ptr.long().diff(), output_size=cols.numel())
        tolerance, factorize = ctx.tolerance, ctx.factorize

        def solve_pair_on_face(c, b):
            return _run(*snapshot[:5], c, b, mask, tolerance, factorize, active)[:2]

        grads = higher_gradients(
            solve_pair_on_face,
            rows,
            cols.long(),
            saved[2:7],
            x,
            y,
            upstream,
            needed,
            mask,
        )
        return None, None, *grads, None, None, None

    grads = iter(
        _adjoint(shared, state, upper, upstream, ctx.tolerance, ctx.factorize, needed)
    )
    return (
        None,
        None,
        *(next(grads) if need else None for need in needed),
        None,
        None,
        None,
    )


solve.register_autograd(_backward, setup_context=_setup)
