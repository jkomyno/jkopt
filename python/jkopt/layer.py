"""PyTorch interface to the native sparse solver and its implicit adjoint."""

import numpy as np
import torch
from torch import Tensor, nn
from torch.autograd.function import once_differentiable

from ._device import DeviceSolve, _Operator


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
    def forward(ctx, layer, costs, targets, values, curvature, compliance):
        x, saved = layer.forward(_array(costs), _array(targets))
        # Each graph owns the solver and solution from its particular forward.
        ctx.layer, ctx.solution = layer, saved
        ctx.save_for_backward(costs, targets, values, curvature, compliance)
        return _restore(x, costs)

    @staticmethod
    @once_differentiable
    def backward(ctx, upstream):
        inputs = ctx.saved_tensors  # Includes PyTorch's in-place mutation check.
        grads = ctx.layer.backward(ctx.solution, _array(upstream))
        results = zip(grads, inputs, ctx.needs_input_grad[1:], strict=True)
        return None, *(_restore(g, t) if needed else None for g, t, needed in results)


def _check(name, tensor, ndim, dtypes):
    if tensor.device.type not in ("cpu", "cuda") or tensor.layout != torch.strided:
        raise ValueError(f"{name} must be a strided CPU or CUDA tensor")
    if tensor.dtype not in dtypes:
        raise TypeError(f"{name} must have dtype in {dtypes}")
    if tensor.ndim != ndim:
        raise ValueError(f"{name} must have {ndim} dimensions")


class QuadraticLayer(nn.Module):
    """Solve a batch of sparse diagonal quadratic programs with implicit gradients.

    The shared matrix A uses one-dimensional CSR row offsets and sorted, unique
    column indices (int32 or int64). Curvature D is positive. Compliance R is
    nonnegative, with zero denoting a hard equality. Pass nn.Parameter for
    trainable values, curvature or compliance. Other tensors become buffers.

    For each sample, return x satisfying D*x + costs = A.T @ y and
    A @ x + R*y = targets. Use strided tensors on one CPU or CUDA device
    with a common float32 or float64 dtype. Both backends solve in float64.
    Only first derivatives are supported.

    method="auto" uses Rust on CPU and cached Cholesky on CUDA for systems
    with at most 512 rows and 1,048,576 matrix entries including zeros.
    Use "cholesky" to request that path on either device within those bounds,
    or "sparse" to force matrix-free solves. Failed factorizations and
    inaccurate solves fall back to sparse iteration.

    Invalid shapes or coefficients raise ValueError, mismatched dtypes raise
    TypeError and failed numerical verification raises RuntimeError.

    >>> layer = QuadraticLayer(torch.tensor([0, 2]), torch.tensor([0, 1]),
    ...                        torch.ones(2), torch.ones(2), torch.zeros(1))
    >>> layer(torch.tensor([[-2., 0.]]), torch.ones(1, 1))
    tensor([[ 1.5000, -0.5000]])
    """

    def __init__(
        self,
        row_ptr: Tensor,
        col_idx: Tensor,
        values: Tensor,
        curvature: Tensor,
        compliance: Tensor,
        *,
        tolerance: float = 1e-10,
        method: str = "auto",
    ):
        super().__init__()
        self.register_buffer("row_ptr", row_ptr)
        self.register_buffer("col_idx", col_idx)
        for name, tensor in (
            ("values", values),
            ("curvature", curvature),
            ("compliance", compliance),
        ):
            if isinstance(tensor, nn.Parameter):
                self.register_parameter(name, tensor)
            else:
                self.register_buffer(name, tensor)
        self.tolerance = tolerance
        self.method = method
        self._cache = None

    def __getstate__(self):
        # Native workspaces are transient, including for deepcopy and spawn.
        return {**super().__getstate__(), "_cache": None}

    @torch.no_grad()
    def _prepare(self, data, factorize):
        # A different stream builds its own factor. No cross-stream reads of
        # cached storage, even when callers synchronize input tensors themselves.
        device = data[0].device
        stream = torch.cuda.current_stream(device) if device.type == "cuda" else None
        key = (
            factorize,
            self.tolerance,
            device,
            stream,
            torch.is_inference_mode_enabled(),
        )
        if self._cache is not None:
            previous, old_key, layer = self._cache
            pairs = list(zip(data, previous, strict=True))
            if key == old_key and all(
                a.shape == b.shape and a.dtype == b.dtype for a, b in pairs
            ):
                # Compare contents to catch writes through shared storage too.
                if stream is None:
                    same = all(torch.equal(a, b) for a, b in pairs)
                else:
                    same = torch.stack([(a == b).all() for a, b in pairs]).all()
                if same:
                    return layer

        snapshot = tuple(t.detach().clone() for t in data)
        if factorize:
            layer = _Operator.prepare(*snapshot).factorized()
        else:
            from . import _native

            ptr, idx, values, curvature, compliance = snapshot
            layer = _native.Layer(
                _array(ptr, torch.int64),
                _array(idx, torch.int64),
                _array(values),
                _array(curvature),
                _array(compliance),
                self.tolerance,
            )
        self._cache = snapshot, key, layer
        return layer

    def forward(self, costs: Tensor, targets: Tensor) -> Tensor:
        """Map [batch, columns] costs and [batch, rows] targets to minimizers."""
        _check("row_ptr", self.row_ptr, 1, (torch.int32, torch.int64))
        _check("col_idx", self.col_idx, 1, (torch.int32, torch.int64))
        _check("costs", costs, 2, (torch.float32, torch.float64))
        _check("targets", targets, 2, (costs.dtype,))
        shared = (
            self.row_ptr,
            self.col_idx,
            self.values,
            self.curvature,
            self.compliance,
        )
        _, _, values, curvature, compliance = shared
        _check("values", values, 1, (costs.dtype,))
        _check("curvature", curvature, 1, (costs.dtype,))
        _check("compliance", compliance, 1, (costs.dtype,))
        if any(t.device != costs.device for t in (*shared, targets)):
            raise ValueError("all quadratic layer tensors must be on the same device")
        batch, n = costs.shape
        if (
            not batch
            or n != curvature.numel()
            or targets.shape != (batch, compliance.numel())
        ):
            raise ValueError(
                "expected costs [batch, columns] and targets [batch, rows]"
            )
        m = targets.shape[1]
        fits = m <= 512 and m * n <= 2**20
        if self.method not in ("auto", "sparse", "cholesky"):
            raise ValueError("method must be auto, sparse or cholesky")
        if self.method == "cholesky" and not fits:
            raise ValueError("Cholesky exceeds the dense workspace limit")
        factorize = self.method == "cholesky" or (
            self.method == "auto" and costs.is_cuda and fits
        )
        if costs.is_cuda or factorize:
            op = self._prepare(shared, True) if factorize else None
            return DeviceSolve.apply(op, *shared, costs, targets, self.tolerance)
        return _Solve.apply(
            self._prepare(shared, False),
            costs,
            targets,
            values,
            curvature,
            compliance,
        )
