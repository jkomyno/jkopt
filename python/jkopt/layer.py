"""PyTorch interface to the native sparse solver and its implicit adjoint."""

import math

import torch
from torch import Tensor, nn

from ._cpu import _Solve, native_layer
from ._device import DeviceSolve, _Operator
from ._inequality import InequalitySolve

if hasattr(torch.library, "custom_op"):
    from ._compiled import solve as _compiled_solve
else:
    _compiled_solve = None


def _check(name, tensor, ndim, dtypes):
    if tensor.device.type not in ("cpu", "cuda") or tensor.layout != torch.strided:
        raise ValueError(f"{name} must be a strided CPU or CUDA tensor")
    if tensor.dtype not in dtypes:
        raise TypeError(f"{name} must have dtype in {dtypes}")
    if tensor.ndim != ndim:
        raise ValueError(f"{name} must have {ndim} dimensions")


class _FixedProjection(nn.Module):
    """A snapshot of the dense map from concatenated costs and targets to x."""

    def __init__(self, matrix, weights=None):
        super().__init__()
        self.register_buffer("matrix", matrix)
        self.register_buffer("weights", weights)

    def forward(self, costs, targets):
        size = self.matrix.shape[0]
        n = self.matrix.shape[1] if self.weights is None else self.weights.numel()
        _check("costs", costs, 2, (self.matrix.dtype,))
        _check("targets", targets, 2, (self.matrix.dtype,))
        if costs.device != self.matrix.device or targets.device != self.matrix.device:
            raise ValueError("all projection tensors must be on the same device")
        batch = costs.shape[0]
        if not batch or costs.shape[1] != n or targets.shape != (batch, size - n):
            raise ValueError("invalid fixed projection dimensions")
        projected = torch.cat((costs, targets), dim=1) @ self.matrix
        if self.weights is None:
            return projected
        return projected @ self.matrix[:n].T - costs * self.weights


class QuadraticLayer(nn.Module):
    """Solve a batch of sparse diagonal quadratic programs with implicit gradients.

    The shared matrix A uses one-dimensional CSR row offsets and sorted, unique
    column indices (int32 or int64). Curvature D is positive. Compliance R is
    nonnegative, with zero denoting a hard equality. Pass nn.Parameter for
    trainable values, curvature or compliance. Other tensors become buffers.

    Optionally mark rows with a Boolean vector inequalities. Each marked
    row enforces A_i @ x <= targets_i and requires zero compliance. Use
    negative coefficients and targets for lower bounds. This dense active-set
    path requires method="auto" and the same size limits as Cholesky.
    Backward raises RuntimeError at ambiguous changes of the active set.

    For each sample, return x satisfying D*x + costs = A.T @ y. Unmarked
    rows satisfy A_i @ x + R_i*y_i = targets_i. Use strided tensors on one
    CPU or CUDA device with a common float32 or float64 dtype. Both backends
    solve in float64.
    Higher derivatives on a stable active set work in eager mode or with
    torch.compile(layer, backend="eager", fullgraph=True). AOTAutograd
    backends support first derivatives.

    With torch.library.custom_op, torch.compile(layer, fullgraph=True)
    captures the solve and its implicit gradient as custom operators.
    Compiled calls rebuild the solver and save a coefficient snapshot for
    backward. Eager calls can reuse a workspace across batches.

    Without inequalities, method="auto" uses Rust on CPU and cached
    Cholesky on CUDA for systems with at most 512 rows and 1,048,576
    matrix entries including zeros.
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
        inequalities: Tensor | None = None,
        tolerance: float = 1e-10,
        method: str = "auto",
    ):
        super().__init__()
        self.register_buffer("row_ptr", row_ptr)
        self.register_buffer("col_idx", col_idx)
        self.register_buffer("inequalities", inequalities)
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
            layer = native_layer(*snapshot, self.tolerance), snapshot[:2]
        self._cache = snapshot, key, layer
        return layer

    def _data(self):
        _check("row_ptr", self.row_ptr, 1, (torch.int32, torch.int64))
        _check("col_idx", self.col_idx, 1, (torch.int32, torch.int64))
        shared = (
            self.row_ptr,
            self.col_idx,
            self.values,
            self.curvature,
            self.compliance,
        )
        _, _, values, curvature, compliance = shared
        _check("values", values, 1, (torch.float32, torch.float64))
        _check("curvature", curvature, 1, (values.dtype,))
        _check("compliance", compliance, 1, (values.dtype,))
        if any(t.device != values.device for t in shared):
            raise ValueError("all quadratic layer tensors must be on the same device")
        return shared

    @torch.inference_mode(False)
    def fixed(self, *, compact: bool = False) -> nn.Module:
        """Snapshot a small fixed problem for repeated costs and targets.

        For wide systems use compact=True to store an (n + m) by m
        factor and n weights instead of an (n + m) by n matrix. Both
        versions support CUDA Graph replay for fixed shapes. Construct
        the snapshot before capture.

        Checks the map once in double precision. The returned
        module uses ordinary PyTorch matmul precision and autograd without
        per-batch residual or finiteness checks. Rebuild after changing data.
        Raises ValueError for trainable coefficients or oversized maps.

        >>> layer = QuadraticLayer(torch.tensor([0, 2]), torch.arange(2),
        ...                        torch.ones(2), torch.ones(2), torch.zeros(1))
        >>> layer.fixed()(torch.zeros(1, 2), torch.ones(1, 1))
        tensor([[0.5000, 0.5000]])
        """
        if self.inequalities is not None:
            raise ValueError("inequalities do not define a fixed linear projection")
        with torch.enable_grad():
            data = self._data()
        if any(t.requires_grad for t in data):
            raise ValueError("fixed projections require frozen coefficients")
        if not math.isfinite(self.tolerance) or self.tolerance <= 0:
            raise ValueError("tolerance must be finite and positive")
        _, _, values, d, r = data
        m, n = r.numel(), d.numel()
        if m > 512 or (m if compact else n) * (n + m) > 2**20:
            raise ValueError("fixed projection exceeds the dense workspace limit")
        op = _Operator.prepare(*data).factorized()
        if compact:
            if op.factor is None:
                raise RuntimeError(
                    "compact projection requires a stable Cholesky factor"
                )
            # L L.T = A D^-1 A.T + R. Store the transpose of
            # L^-1 [A D^-1, I]. The first n rows also recover x from
            # the whitened dual, without ever constructing an n by n map.
            identity = torch.eye(m, device=d.device, dtype=torch.float64)
            rhs = torch.cat((op.matrix * op.weights, identity), dim=1)
            transform = torch.linalg.solve_triangular(op.factor, rhs, upper=False)
            matrix = transform.T.to(values.dtype).contiguous()
            weights = op.weights.to(values.dtype)
            residual = (op.factor @ transform - rhs).abs()
            if not (
                torch.isfinite(matrix).all()
                & torch.isfinite(weights).all()
                & (residual <= self.tolerance * (1 + rhs.abs())).all()
            ):
                raise RuntimeError("compact projection failed numerical verification")
            return _FixedProjection(matrix, weights)
        # For constant A, D and R the KKT right-hand side is linear in (c,b).
        # Solve all basis vectors together. No explicit inverse is needed.
        basis = torch.eye(n + m, device=values.device, dtype=torch.float64)
        matrix, _ = op.solve(basis[:, :n], basis[:, n:], self.tolerance)
        matrix = matrix.to(values.dtype).contiguous()
        if not torch.isfinite(matrix).all():
            raise RuntimeError("fixed projection exceeds output range")
        return _FixedProjection(matrix)

    def forward(self, costs: Tensor, targets: Tensor) -> Tensor:
        """Map [batch, columns] costs and [batch, rows] targets to minimizers."""
        shared = self._data()
        _, _, values, curvature, compliance = shared
        _check("costs", costs, 2, (values.dtype,))
        _check("targets", targets, 2, (values.dtype,))
        if costs.device != values.device or targets.device != values.device:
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
        mask = self.inequalities
        if mask is not None:
            _check("inequalities", mask, 1, (torch.bool,))
            if mask.shape != compliance.shape or mask.device != costs.device:
                raise ValueError(
                    "expected one inequality flag per row on the input device"
                )
            if self.method != "auto" or not fits:
                raise ValueError(
                    "inequalities require method='auto' within the dense workspace limit"
                )
        if self.method not in ("auto", "sparse", "cholesky"):
            raise ValueError("method must be auto, sparse or cholesky")
        if self.method == "cholesky" and not fits:
            raise ValueError("Cholesky exceeds the dense workspace limit")
        factorize = self.method == "cholesky" or (
            self.method == "auto" and costs.is_cuda and fits
        )
        if _compiled_solve is not None and torch.compiler.is_compiling():
            x, *_ = _compiled_solve(
                *shared, costs, targets, mask, self.tolerance, factorize
            )
            return x.to(costs.dtype)
        if mask is not None:
            return InequalitySolve.apply(*shared, mask, costs, targets, self.tolerance)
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
