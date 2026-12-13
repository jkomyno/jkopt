"""CPU tensor conversion and native sparse solves."""

import numpy as np
import torch
from torch import Tensor

from ._device import higher_gradients


def native_layer(ptr, cols, values, d, r, tolerance):
    from . import _native

    return _native.Layer(
        _array(ptr, torch.int64),
        _array(cols, torch.int64),
        _array(values),
        _array(d),
        _array(r),
        tolerance,
    )


def solve_pair(ptr, cols, values, d, r, costs, targets, tolerance):
    """Return both sides of a fresh native solve in double precision."""
    layer = native_layer(ptr, cols, values, d, r, tolerance)
    x, saved = layer.forward(_array(costs), _array(targets))
    return torch.from_numpy(x).view_as(costs), torch.from_numpy(saved.dual()).view_as(
        targets
    )


def _array(tensor: Tensor, dtype=torch.float64):
    return tensor.detach().resolve_neg().to(dtype).contiguous().view(-1).numpy()


def _restore(array: np.ndarray, like: Tensor) -> Tensor:
    if like.dtype == torch.float32:
        # A verified double-precision solution or adjoint can still overflow.
        with np.errstate(over="raise"):
            try:
                array = array.astype(np.float32)
            except FloatingPointError as exc:
                raise RuntimeError(
                    "quadratic layer result exceeds float32 range"
                ) from exc
    return torch.from_numpy(array).view_as(like)


class _Solve(torch.autograd.Function):
    @staticmethod
    def forward(ctx, prepared, costs, targets, values, curvature, compliance):
        layer, (ptr, cols) = prepared
        x, saved = layer.forward(_array(costs), _array(targets))
        # Each graph owns the solver and solution from its particular forward.
        ctx.layer, ctx.solution = layer, saved
        ctx.save_for_backward(costs, targets, values, curvature, compliance, ptr, cols)
        return _restore(x, costs)

    @staticmethod
    def backward(ctx, upstream):
        inputs = ctx.saved_tensors[:5]  # Also checks in-place mutations.
        if torch.is_grad_enabled():
            c, b, a, d, r = inputs
            ptr, cols = ctx.saved_tensors[5:]
            rows = torch.repeat_interleave(ptr.long().diff(), output_size=cols.numel())
            layer = ctx.layer

            def solve(costs, targets):
                primal, dual = layer.adjoint(_array(costs), _array(targets))
                return (
                    torch.from_numpy(primal).view_as(costs),
                    torch.from_numpy(dual).view_as(targets),
                )

            da, dd, dr, dc, db = higher_gradients(
                solve,
                rows,
                cols.long(),
                (a, d, r, c, b),
                torch.from_numpy(ctx.solution.primal()).view_as(c),
                torch.from_numpy(ctx.solution.dual()).view_as(b),
                upstream,
                ctx.needs_input_grad[3:] + ctx.needs_input_grad[1:3],
            )
            return None, dc, db, da, dd, dr

        grads = ctx.layer.backward(ctx.solution, _array(upstream))
        results = zip(grads, inputs, ctx.needs_input_grad[1:], strict=True)
        return None, *(_restore(g, t) if needed else None for g, t, needed in results)
