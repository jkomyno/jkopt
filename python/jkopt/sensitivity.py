"""Differentiable LP and QP sensitivity API (diffcp-style JVP and VJP)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from . import _native
from .solver import Problem, Solution, Solver
from .types import InvalidProblemError, NonDifferentiableError, Settings


def has_direct() -> bool:
    """Return True when the native extension was compiled with ``direct``."""
    return _native.has_direct()


def _require_direct() -> None:
    if not _native.has_direct():
        raise RuntimeError(
            "Sensitivity requires building jkopt with the 'direct' Cargo feature"
        )


def _f64(values: object, *, name: str) -> np.ndarray:
    arr = np.ascontiguousarray(values, dtype=np.float64)
    if arr.ndim != 1:
        raise InvalidProblemError(f"{name} must be a 1D array, got shape {arr.shape}")
    return arr


@dataclass(frozen=True)
class ProblemTangent:
    """Perturbation of problem data, or gradient with respect to it."""

    objective: np.ndarray
    row_lower: np.ndarray
    row_upper: np.ndarray
    var_lower: np.ndarray
    var_upper: np.ndarray
    constraints: np.ndarray
    quadratic: np.ndarray

    @classmethod
    def zeros(cls, problem: Problem) -> ProblemTangent:
        _require_direct()
        raw = _native.ProblemTangent.zeros(problem._inner)
        return cls._from_inner(raw)

    @classmethod
    def _from_inner(cls, raw: _native.ProblemTangent) -> ProblemTangent:
        return cls(
            objective=raw.objective,
            row_lower=raw.row_lower,
            row_upper=raw.row_upper,
            var_lower=raw.var_lower,
            var_upper=raw.var_upper,
            constraints=raw.constraints,
            quadratic=raw.quadratic,
        )

    def _to_inner(self) -> _native.ProblemTangent:
        return _native.ProblemTangent(
            _f64(self.objective, name="objective"),
            _f64(self.row_lower, name="row_lower"),
            _f64(self.row_upper, name="row_upper"),
            _f64(self.var_lower, name="var_lower"),
            _f64(self.var_upper, name="var_upper"),
            _f64(self.constraints, name="constraints"),
            _f64(self.quadratic, name="quadratic"),
        )


@dataclass(frozen=True)
class SolutionTangent:
    """Perturbation of an optimal solution, or upstream gradient on it."""

    x: np.ndarray
    y: np.ndarray
    objective: float = 0.0

    @classmethod
    def zeros(cls, problem: Problem) -> SolutionTangent:
        _require_direct()
        raw = _native.SolutionTangent.zeros(problem._inner)
        return cls._from_inner(raw)

    @classmethod
    def _from_inner(cls, raw: _native.SolutionTangent) -> SolutionTangent:
        return cls(x=raw.x, y=raw.y, objective=raw.objective)

    def _to_inner(self) -> _native.SolutionTangent:
        return _native.SolutionTangent(
            _f64(self.x, name="x"),
            _f64(self.y, name="y"),
            float(self.objective),
        )


class Sensitivity:
    """Implicit JVP/VJP operator around an optimal LP or convex QP solution."""

    def __init__(self, problem: Problem, solution: Solution) -> None:
        _require_direct()
        try:
            self._inner = _native.Sensitivity(problem._inner, solution._inner)
        except ValueError as exc:
            raise NonDifferentiableError(str(exc)) from exc

    def jvp(self, change: ProblemTangent) -> SolutionTangent:
        inner = change._to_inner()
        try:
            return SolutionTangent._from_inner(self._inner.jvp(inner))
        except ValueError as exc:
            msg = str(exc)
            if "length" in msg or "dimension" in msg or "mismatch" in msg:
                raise InvalidProblemError(msg) from exc
            raise NonDifferentiableError(msg) from exc

    def vjp(self, upstream: SolutionTangent) -> ProblemTangent:
        inner = upstream._to_inner()
        try:
            return ProblemTangent._from_inner(self._inner.vjp(inner))
        except ValueError as exc:
            msg = str(exc)
            if "length" in msg or "dimension" in msg or "mismatch" in msg:
                raise InvalidProblemError(msg) from exc
            raise NonDifferentiableError(msg) from exc


def solve_and_derivative(
    problem: Problem,
    settings: Settings | None = None,
    *,
    method: str = "auto",
) -> tuple[
    Solution,
    Callable[[ProblemTangent], SolutionTangent],
    Callable[[SolutionTangent], ProblemTangent],
]:
    """Solve an LP or convex QP and return ``(solution, derivative, adjoint_derivative)``.

    Mirrors ``diffcp.solve_and_derivative`` using jkopt's sparse active-set
    :class:`Sensitivity` factorization. Raises :class:`NonDifferentiableError`
    when the solution is not optimal, not unique, or degenerate.
    """
    _require_direct()
    solver = Solver(problem, settings, method=method)
    solution = solver.solve()
    sens = Sensitivity(problem, solution)
    return solution, sens.jvp, sens.vjp
