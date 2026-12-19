"""General differentiable LP/QP PyTorch layer backed by jkopt.Sensitivity."""

from __future__ import annotations

import numpy as np
import torch
from torch import Tensor, nn

from .sensitivity import ProblemTangent, Sensitivity, SolutionTangent, has_direct
from .solver import Problem, Solver
from .types import Settings


def _to_numpy_f64(tensor: Tensor) -> np.ndarray:
    if tensor.device.type != "cpu":
        raise ValueError("QpLayer only supports CPU tensors")
    if tensor.dtype not in (torch.float32, torch.float64):
        raise TypeError(f"QpLayer requires float32 or float64 tensors, got {tensor.dtype}")
    return tensor.detach().to(torch.float64).contiguous().numpy()


def _from_numpy(arr: np.ndarray, *, dtype: torch.dtype, device: torch.device) -> Tensor:
    # Copy read-only zero-copy solver buffers so PyTorch owns writable storage.
    writable = np.array(arr, dtype=np.float64, copy=not arr.flags.writeable)
    return torch.from_numpy(np.ascontiguousarray(writable, dtype=np.float64)).to(
        dtype=dtype, device=device
    )


class _QpSolve(torch.autograd.Function):
    @staticmethod
    def forward(  # type: ignore[override]
        ctx,
        objective: Tensor,
        a_values: Tensor,
        row_lower: Tensor,
        row_upper: Tensor,
        var_lower: Tensor,
        var_upper: Tensor,
        q_values: Tensor | None,
        a_row_ptr: np.ndarray,
        a_col_idx: np.ndarray,
        q_row_ptr: np.ndarray | None,
        q_col_idx: np.ndarray | None,
        settings: Settings,
        method: str,
    ) -> tuple[Tensor, Tensor]:
        if not has_direct():
            raise RuntimeError("QpLayer requires building jkopt with the 'direct' Cargo feature")

        dtype = objective.dtype
        device = objective.device

        obj_np = _to_numpy_f64(objective)
        a_np = _to_numpy_f64(a_values)
        rlo_np = _to_numpy_f64(row_lower)
        rhi_np = _to_numpy_f64(row_upper)
        vlo_np = _to_numpy_f64(var_lower)
        vhi_np = _to_numpy_f64(var_upper)

        quadratic = None
        if q_values is not None:
            if q_row_ptr is None or q_col_idx is None:
                raise ValueError("q_row_ptr and q_col_idx must be set when q_values is provided")
            quadratic = (q_row_ptr, q_col_idx, _to_numpy_f64(q_values))

        problem = Problem(
            objective=obj_np,
            constraints=(a_row_ptr, a_col_idx, a_np),
            row_lower=rlo_np,
            row_upper=rhi_np,
            var_lower=vlo_np,
            var_upper=vhi_np,
            quadratic=quadratic,
        )
        solution = Solver(problem, settings=settings, method=method).solve()
        sens = Sensitivity(problem, solution)

        ctx.sens = sens
        ctx.has_q = q_values is not None
        ctx.dtype = dtype
        ctx.device = device
        ctx.shapes = (
            objective.shape,
            a_values.shape,
            row_lower.shape,
            row_upper.shape,
            var_lower.shape,
            var_upper.shape,
            None if q_values is None else q_values.shape,
        )

        x = _from_numpy(solution.x, dtype=dtype, device=device)
        y = _from_numpy(solution.y, dtype=dtype, device=device)
        return x, y

    @staticmethod
    def backward(ctx, grad_x: Tensor | None, grad_y: Tensor | None):  # type: ignore[override]
        sens: Sensitivity = ctx.sens
        dtype = ctx.dtype
        device = ctx.device
        n = ctx.shapes[0][0]
        m = ctx.shapes[2][0]

        gx = np.zeros(n, dtype=np.float64) if grad_x is None else _to_numpy_f64(grad_x)
        gy = np.zeros(m, dtype=np.float64) if grad_y is None else _to_numpy_f64(grad_y)
        pt: ProblemTangent = sens.vjp(SolutionTangent(x=gx, y=gy, objective=0.0))

        g_obj = _from_numpy(pt.objective, dtype=dtype, device=device)
        g_a = _from_numpy(pt.constraints, dtype=dtype, device=device)
        g_rlo = _from_numpy(pt.row_lower, dtype=dtype, device=device)
        g_rhi = _from_numpy(pt.row_upper, dtype=dtype, device=device)
        g_vlo = _from_numpy(pt.var_lower, dtype=dtype, device=device)
        g_vhi = _from_numpy(pt.var_upper, dtype=dtype, device=device)
        g_q = _from_numpy(pt.quadratic, dtype=dtype, device=device) if ctx.has_q else None

        return (
            g_obj,
            g_a,
            g_rlo,
            g_rhi,
            g_vlo,
            g_vhi,
            g_q,
            None,
            None,
            None,
            None,
            None,
            None,
        )


class QpLayer(nn.Module):
    """Differentiable general sparse LP/QP layer for PyTorch (CPU).

    Wraps :class:`jkopt.Sensitivity` for arbitrary sparse constraint matrices
    ``A`` and optional symmetric Hessians ``Q``. The sparsity patterns are fixed
    at construction; values, linear objectives, and bounds are differentiable
    tensors.

    For diagonal quadratic projections with GPU support, use
    :class:`jkopt.QuadraticLayer`.
    """

    def __init__(
        self,
        a_row_ptr: np.ndarray | Tensor,
        a_col_idx: np.ndarray | Tensor,
        *,
        q_row_ptr: np.ndarray | Tensor | None = None,
        q_col_idx: np.ndarray | Tensor | None = None,
        settings: Settings | None = None,
        method: str = "auto",
    ) -> None:
        super().__init__()
        self.a_row_ptr = np.ascontiguousarray(
            a_row_ptr.detach().cpu().numpy() if isinstance(a_row_ptr, Tensor) else a_row_ptr,
            dtype=np.int64,
        )
        self.a_col_idx = np.ascontiguousarray(
            a_col_idx.detach().cpu().numpy() if isinstance(a_col_idx, Tensor) else a_col_idx,
            dtype=np.int64,
        )
        self.q_row_ptr = (
            None
            if q_row_ptr is None
            else np.ascontiguousarray(
                q_row_ptr.detach().cpu().numpy() if isinstance(q_row_ptr, Tensor) else q_row_ptr,
                dtype=np.int64,
            )
        )
        self.q_col_idx = (
            None
            if q_col_idx is None
            else np.ascontiguousarray(
                q_col_idx.detach().cpu().numpy() if isinstance(q_col_idx, Tensor) else q_col_idx,
                dtype=np.int64,
            )
        )
        self.settings = Settings(tolerance=1e-10) if settings is None else settings
        self.method = method

    def forward(
        self,
        objective: Tensor,
        a_values: Tensor,
        row_lower: Tensor,
        row_upper: Tensor,
        var_lower: Tensor,
        var_upper: Tensor,
        q_values: Tensor | None = None,
    ) -> tuple[Tensor, Tensor]:
        """Solve the LP/QP and return ``(x, y)`` with implicit backward gradients."""
        return _QpSolve.apply(
            objective,
            a_values,
            row_lower,
            row_upper,
            var_lower,
            var_upper,
            q_values,
            self.a_row_ptr,
            self.a_col_idx,
            self.q_row_ptr,
            self.q_col_idx,
            self.settings,
            self.method,
        )
