"""Matrix and session API wrapping the native jkopt solver."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
import operator
from pathlib import Path

import numpy as np

from . import _native
from .types import (
    BasisStatus,
    InvalidProblemError,
    MilpStatus,
    Sense,
    Settings,
    SolverError,
    Status,
)


def _call(fn, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except InvalidProblemError:
        raise
    except ValueError as exc:
        raise InvalidProblemError(str(exc)) from exc
    except RuntimeError as exc:
        raise SolverError(str(exc)) from exc


def _index(value: object, *, name: str) -> int:
    if isinstance(value, bool):
        raise InvalidProblemError(f"{name} must be an integer, not bool")
    try:
        return operator.index(value)
    except TypeError as exc:
        raise InvalidProblemError(f"{name} must be an integer, got {type(value).__name__}") from exc


def _f64(values: object, *, name: str) -> np.ndarray:
    arr = np.ascontiguousarray(values, dtype=np.float64)
    if arr.ndim != 1:
        raise InvalidProblemError(f"{name} must be a 1D array, got shape {arr.shape}")
    return arr


def _i64(values: object, *, name: str) -> np.ndarray:
    raw = np.asarray(values)
    if raw.ndim != 1:
        raise InvalidProblemError(f"{name} must be a 1D array, got shape {raw.shape}")
    if raw.dtype == np.bool_ or not np.issubdtype(raw.dtype, np.integer):
        raise InvalidProblemError(f"{name} must have an integer dtype, got {raw.dtype}")
    return np.ascontiguousarray(raw, dtype=np.int64)


def _as_csr(
    matrix: object,
    *,
    num_rows: int,
    num_cols: int,
    name: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert a CSR tuple, SciPy sparse matrix, or dense 2D array to CSR arrays."""
    if isinstance(matrix, tuple) and len(matrix) == 3:
        ptr = _i64(matrix[0], name=f"{name}.row_ptr")
        idx = _i64(matrix[1], name=f"{name}.col_idx")
        vals = _f64(matrix[2], name=f"{name}.values")
        return ptr, idx, vals

    # Duck-type scipy.sparse matrices without importing scipy.
    if hasattr(matrix, "tocsr") and hasattr(matrix, "shape"):
        csr = matrix.tocsr(copy=True)
        if csr.shape != (num_rows, num_cols):
            raise InvalidProblemError(
                f"{name} shape {csr.shape} does not match ({num_rows}, {num_cols})"
            )
        csr.sum_duplicates()
        csr.sort_indices()
        return (
            np.ascontiguousarray(csr.indptr, dtype=np.int64),
            np.ascontiguousarray(csr.indices, dtype=np.int64),
            np.ascontiguousarray(csr.data, dtype=np.float64),
        )

    dense = np.asarray(matrix, dtype=np.float64)
    if dense.ndim != 2 or dense.shape != (num_rows, num_cols):
        raise InvalidProblemError(
            f"{name} must be a 2D array of shape ({num_rows}, {num_cols}), "
            "a scipy.sparse matrix, or a (row_ptr, col_idx, values) tuple"
        )
    row_ptr = np.zeros(num_rows + 1, dtype=np.int64)
    col_chunks: list[np.ndarray] = []
    val_chunks: list[np.ndarray] = []
    for r in range(num_rows):
        nz = np.flatnonzero(dense[r] != 0.0)
        row_ptr[r + 1] = row_ptr[r] + nz.size
        if nz.size:
            col_chunks.append(nz.astype(np.int64, copy=False))
            val_chunks.append(dense[r, nz])
    col_idx = np.concatenate(col_chunks) if col_chunks else np.empty(0, dtype=np.int64)
    values = np.concatenate(val_chunks) if val_chunks else np.empty(0, dtype=np.float64)
    return row_ptr, col_idx, values


class SecondOrderCone:
    """Affine second-order cone constraint on consecutive free rows."""

    def __init__(self, first_row: int, offset: object) -> None:
        self._inner = _call(
            _native.SecondOrderCone,
            _index(first_row, name="first_row"),
            _f64(offset, name="offset"),
        )

    @property
    def first_row(self) -> int:
        return self._inner.first_row

    @property
    def dim(self) -> int:
        return self._inner.dim

    @property
    def offset(self) -> np.ndarray:
        return self._inner.offset

    def __repr__(self) -> str:
        return f"SecondOrderCone(first_row={self.first_row}, dim={self.dim})"


class Indicator:
    """Row constraint enforced only when a binary column equals ``value``."""

    def __init__(
        self,
        row: int,
        column: int,
        value: bool,
        lower: float = float("-inf"),
        upper: float = float("inf"),
    ) -> None:
        self._inner = _call(
            _native.Indicator,
            _index(row, name="row"),
            _index(column, name="column"),
            bool(value),
            float(lower),
            float(upper),
        )

    @property
    def row(self) -> int:
        return self._inner.row

    @property
    def column(self) -> int:
        return self._inner.column

    @property
    def value(self) -> bool:
        return self._inner.value

    @property
    def lower(self) -> float:
        return self._inner.lower

    @property
    def upper(self) -> float:
        return self._inner.upper

    def __repr__(self) -> str:
        return (
            f"Indicator(row={self.row}, column={self.column}, "
            f"value={self.value}, lower={self.lower}, upper={self.upper})"
        )


@dataclass(frozen=True)
class Progress:
    """Snapshot of a running solve's progress."""

    iterations: int
    nodes: int
    incumbent: float | None
    best_bound: float | None


class Control:
    """Thread-safe handle to cancel a solve and inspect its live progress."""

    def __init__(self) -> None:
        self._inner = _native.Control()

    def cancel(self) -> None:
        self._inner.cancel()

    def reset(self) -> None:
        self._inner.reset()

    def is_cancelled(self) -> bool:
        return self._inner.is_cancelled()

    def progress(self) -> Progress:
        p = self._inner.progress()
        return Progress(
            iterations=p.iterations,
            nodes=p.nodes,
            incumbent=p.incumbent,
            best_bound=p.best_bound,
        )


@dataclass(frozen=True)
class Residuals:
    """Relative optimality residuals measured in f64 on the original problem."""

    primal: float
    dual: float
    gap: float


class Certificate:
    """Independently verifiable witness for infeasibility or unboundedness."""

    def __init__(self, inner: _native.Certificate) -> None:
        self._inner = inner

    @property
    def kind(self) -> str:
        return self._inner.kind

    @property
    def y(self) -> np.ndarray | None:
        return self._inner.y

    @property
    def feasible(self) -> np.ndarray | None:
        return self._inner.feasible

    @property
    def direction(self) -> np.ndarray | None:
        return self._inner.direction

    def verify(self, problem: Problem) -> bool:
        return self._inner.verify(problem._inner)

    def __repr__(self) -> str:
        return f"Certificate(kind={self.kind!r})"


class Solution:
    """Outcome of a continuous LP, QP, or SOCP solve."""

    def __init__(self, inner: _native.Solution) -> None:
        self._inner = inner
        self.status = Status(inner.status)
        self.certificate = (
            None if inner.certificate is None else Certificate(inner.certificate)
        )
        r = inner.residuals
        self.residuals = Residuals(primal=r.primal, dual=r.dual, gap=r.gap)

    @property
    def x(self) -> np.ndarray:
        return self._inner.x

    @property
    def y(self) -> np.ndarray:
        return self._inner.y

    @property
    def objective(self) -> float:
        return self._inner.objective

    @property
    def dual_objective(self) -> float:
        return self._inner.dual_objective

    @property
    def iterations(self) -> int:
        return self._inner.iterations

    @property
    def restarts(self) -> int:
        return self._inner.restarts

    @property
    def solve_time(self) -> float:
        return self._inner.solve_time

    def __repr__(self) -> str:
        return (
            f"Solution(status={self.status.value!r}, objective={self.objective!r}, "
            f"iterations={self.iterations}, solve_time={self.solve_time:.4g}s)"
        )


class Incumbent:
    """A verified feasible mixed-integer point."""

    def __init__(self, inner: _native.Incumbent) -> None:
        self._inner = inner

    @property
    def x(self) -> np.ndarray:
        return self._inner.x

    @property
    def objective(self) -> float:
        return self._inner.objective

    @property
    def violation(self) -> float:
        return self._inner.violation


class MilpSolution:
    """Outcome of a mixed-integer linear solve."""

    def __init__(self, inner: _native.MilpSolution) -> None:
        self._inner = inner
        self.status = MilpStatus(inner.status)
        self.incumbent = (
            None if inner.incumbent is None else Incumbent(inner.incumbent)
        )

    @property
    def method(self) -> str:
        return self._inner.method

    @property
    def first_incumbent_time(self) -> float | None:
        return self._inner.first_incumbent_time

    @property
    def best_bound(self) -> float | None:
        return self._inner.best_bound

    @property
    def gap(self) -> float | None:
        return self._inner.gap

    @property
    def nodes(self) -> int:
        return self._inner.nodes

    @property
    def iterations(self) -> int:
        return self._inner.iterations

    @property
    def solve_time(self) -> float:
        return self._inner.solve_time

    def __repr__(self) -> str:
        obj = None if self.incumbent is None else self.incumbent.objective
        return (
            f"MilpSolution(status={self.status.value!r}, objective={obj!r}, "
            f"nodes={self.nodes}, method={self.method!r})"
        )


class Problem:
    """Bounded-form convex LP, QP, or SOCP problem."""

    def __init__(
        self,
        objective: object,
        constraints: object,
        row_lower: object,
        row_upper: object,
        var_lower: object | None = None,
        var_upper: object | None = None,
        *,
        sense: Sense | str = Sense.MINIMIZE,
        offset: float = 0.0,
        quadratic: object | None = None,
        cones: Sequence[SecondOrderCone] | None = None,
        _inner: _native.Problem | None = None,
    ) -> None:
        if _inner is not None:
            self._inner = _inner
            return

        obj = _f64(objective, name="objective")
        rlo = _f64(row_lower, name="row_lower")
        rhi = _f64(row_upper, name="row_upper")
        n = obj.size
        m = rlo.size
        vlo = (
            np.zeros(n, dtype=np.float64)
            if var_lower is None
            else _f64(var_lower, name="var_lower")
        )
        vhi = (
            np.full(n, np.inf, dtype=np.float64)
            if var_upper is None
            else _f64(var_upper, name="var_upper")
        )
        ptr, idx, vals = _as_csr(
            constraints, num_rows=m, num_cols=n, name="constraints"
        )
        q_ptr = q_idx = q_vals = None
        if quadratic is not None:
            q_ptr, q_idx, q_vals = _as_csr(
                quadratic, num_rows=n, num_cols=n, name="quadratic"
            )
        cone_inners = None if cones is None else [c._inner for c in cones]
        self._inner = _call(
            _native.Problem,
            str(sense),
            obj,
            ptr,
            idx,
            vals,
            rlo,
            rhi,
            vlo,
            vhi,
            offset=float(offset),
            q_row_ptr=q_ptr,
            q_col_idx=q_idx,
            q_values=q_vals,
            cones=cone_inners,
        )

    @classmethod
    def _from_inner(cls, inner: _native.Problem) -> Problem:
        obj = cls.__new__(cls)
        obj._inner = inner
        return obj

    @classmethod
    def from_scipy(
        cls,
        c: object,
        A: object,
        row_lower: object,
        row_upper: object,
        var_lower: object | None = None,
        var_upper: object | None = None,
        *,
        sense: Sense | str = Sense.MINIMIZE,
        offset: float = 0.0,
        P: object | None = None,
        cones: Sequence[SecondOrderCone] | None = None,
    ) -> Problem:
        """Construct a :class:`Problem` using SciPy-style ``(c, A, P)`` naming."""
        return cls(
            objective=c,
            constraints=A,
            row_lower=row_lower,
            row_upper=row_upper,
            var_lower=var_lower,
            var_upper=var_upper,
            sense=sense,
            offset=offset,
            quadratic=P,
            cones=cones,
        )

    @property
    def num_vars(self) -> int:
        return self._inner.num_vars

    @property
    def num_rows(self) -> int:
        return self._inner.num_rows

    @property
    def sense(self) -> Sense:
        return Sense(self._inner.sense)

    @property
    def offset(self) -> float:
        return self._inner.offset

    @property
    def objective(self) -> np.ndarray:
        return self._inner.objective

    @property
    def row_lower(self) -> np.ndarray:
        return self._inner.row_lower

    @property
    def row_upper(self) -> np.ndarray:
        return self._inner.row_upper

    @property
    def var_lower(self) -> np.ndarray:
        return self._inner.var_lower

    @property
    def var_upper(self) -> np.ndarray:
        return self._inner.var_upper

    @property
    def has_quadratic(self) -> bool:
        return self._inner.has_quadratic

    @property
    def num_cones(self) -> int:
        return self._inner.num_cones

    def objective_value(self, x: object) -> float:
        return self._inner.objective_value(_f64(x, name="x"))

    def __repr__(self) -> str:
        return (
            f"Problem(sense={self.sense.value!r}, num_vars={self.num_vars}, "
            f"num_rows={self.num_rows}, has_quadratic={self.has_quadratic}, "
            f"num_cones={self.num_cones})"
        )


class Solver:
    """Reusable solver session supporting warm starts and data updates."""

    def __init__(
        self,
        problem: Problem,
        settings: Settings | None = None,
        *,
        method: str = "auto",
    ) -> None:
        cfg = Settings() if settings is None else settings
        self._inner = _call(_native.Solver, problem._inner, method=method, **cfg.to_kwargs())

    @property
    def problem(self) -> Problem:
        return Problem._from_inner(_call(self._inner.problem))

    def solve(self) -> Solution:
        return Solution(_call(self._inner.solve))

    def crossover(self, settings: Settings | None = None) -> int:
        cfg = Settings() if settings is None else settings
        return _call(self._inner.crossover, **cfg.to_kwargs())

    def basis(self) -> tuple[list[BasisStatus], list[BasisStatus]] | None:
        raw = _call(self._inner.basis)
        if raw is None:
            return None
        cols, rows = raw
        return ([BasisStatus(s) for s in cols], [BasisStatus(s) for s in rows])

    def warm_start(self, x: object, y: object) -> None:
        _call(self._inner.warm_start, _f64(x, name="x"), _f64(y, name="y"))

    def set_objective(self, objective: object) -> None:
        _call(self._inner.set_objective, _f64(objective, name="objective"))

    def set_row_bounds(self, lower: object, upper: object) -> None:
        _call(
            self._inner.set_row_bounds,
            _f64(lower, name="lower"),
            _f64(upper, name="upper"),
        )

    def set_var_bounds(self, lower: object, upper: object) -> None:
        _call(
            self._inner.set_var_bounds,
            _f64(lower, name="lower"),
            _f64(upper, name="upper"),
        )


class MpsModel:
    """Parsed MPS or QPS model with names, integer columns, and indicators."""

    def __init__(self, inner: _native.MpsModel) -> None:
        self._inner = inner

    @property
    def name(self) -> str:
        return self._inner.name

    @property
    def problem(self) -> Problem:
        return Problem._from_inner(self._inner.problem)

    @property
    def row_names(self) -> list[str]:
        return self._inner.row_names

    @property
    def column_names(self) -> list[str]:
        return self._inner.column_names

    @property
    def integer_columns(self) -> list[int]:
        return self._inner.integer_columns

    @property
    def indicators(self) -> list[Indicator]:
        return [
            Indicator(i.row, i.column, i.value, i.lower, i.upper)
            for i in self._inner.indicators
        ]

    def solve_milp(
        self,
        settings: Settings | None = None,
        *,
        node_limit: int = 10_000,
    ) -> MilpSolution:
        cfg = Settings() if settings is None else settings
        return MilpSolution(
            self._inner.solve_milp(node_limit=int(node_limit), **cfg.to_kwargs())
        )


def has_wgpu() -> bool:
    """Return True when the native extension was compiled with ``wgpu`` (Metal/Vulkan/DX12)."""
    return _native.has_wgpu()


def has_cuda() -> bool:
    """Return True when the native extension was compiled with ``cuda``."""
    return _native.has_cuda()


def parse_mps(text: str) -> MpsModel:
    """Parse MPS text into an :class:`MpsModel`."""
    return MpsModel(_call(_native.parse_mps, text))


def parse_qps(text: str) -> MpsModel:
    """Parse QPS text into an :class:`MpsModel`."""
    return MpsModel(_call(_native.parse_qps, text))


def read_model(path: str | Path) -> MpsModel:
    """Read an ``.mps`` or ``.qps`` file from disk."""
    p = Path(path)
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() == ".qps":
        return parse_qps(text)
    return parse_mps(text)


def solve_milp(
    problem: Problem,
    integer_columns: Iterable[int],
    indicators: Sequence[Indicator] | None = None,
    *,
    settings: Settings | None = None,
    node_limit: int = 10_000,
) -> MilpSolution:
    """Solve a mixed-integer linear program with optional indicator rows."""
    cfg = Settings() if settings is None else settings
    cols = [_index(c, name="integer_column") for c in integer_columns]
    inds = None if indicators is None else [i._inner for i in indicators]
    return MilpSolution(
        _call(
            _native.solve_milp,
            problem._inner,
            cols,
            inds,
            node_limit=_index(node_limit, name="node_limit"),
            **cfg.to_kwargs(),
        )
    )
