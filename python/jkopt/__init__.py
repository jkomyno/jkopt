"""Linear, mixed-integer linear, convex quadratic, conic and differentiable optimization."""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import flight, game, trajectory
from .model import Constr, LinExpr, Model, QuadExpr, Var, quicksum
from .sensitivity import (
    ProblemTangent,
    Sensitivity,
    SolutionTangent,
    has_direct,
    solve_and_derivative,
)
from .solver import (
    Certificate,
    Control,
    Incumbent,
    Indicator,
    MilpSolution,
    MpsModel,
    Problem,
    Progress,
    Residuals,
    SecondOrderCone,
    Solution,
    Solver,
    has_cuda,
    has_wgpu,
    parse_mps,
    parse_qps,
    read_model,
    solve_milp,
)
from .types import (
    BasisStatus,
    InvalidProblemError,
    JkoptError,
    MilpStatus,
    NonDifferentiableError,
    Precision,
    Sense,
    Settings,
    SolverError,
    Status,
)

if TYPE_CHECKING:
    from .layer import QuadraticLayer as QuadraticLayer

__all__ = [
    "BasisStatus",
    "Certificate",
    "Constr",
    "Control",
    "Incumbent",
    "Indicator",
    "InvalidProblemError",
    "JkoptError",
    "LinExpr",
    "MilpSolution",
    "MilpStatus",
    "Model",
    "MpsModel",
    "NonDifferentiableError",
    "Precision",
    "Problem",
    "ProblemTangent",
    "Progress",
    "QuadExpr",
    "Residuals",
    "SecondOrderCone",
    "Sense",
    "Sensitivity",
    "Settings",
    "Solution",
    "SolutionTangent",
    "Solver",
    "SolverError",
    "Status",
    "Var",
    "flight",
    "game",
    "has_cuda",
    "has_direct",
    "has_wgpu",
    "parse_mps",
    "parse_qps",
    "quicksum",
    "read_model",
    "solve_and_derivative",
    "solve_milp",
    "trajectory",
]


def __getattr__(name: str) -> object:
    # Lazily import PyTorch-dependent layer so core jkopt works without torch.
    if name == "QuadraticLayer":
        from .layer import QuadraticLayer

        return QuadraticLayer
    if name == "QpLayer":
        from .qp_layer import QpLayer

        return QpLayer
    if name == "JKOPT":
        from .cvxpy import JKOPT

        return JKOPT
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
