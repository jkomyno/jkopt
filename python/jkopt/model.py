"""Ergonomic optimization modelling API inspired by highspy and gurobipy."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
import math
from typing import overload

import numpy as np

from .solver import (
    Indicator,
    MilpSolution,
    Problem,
    SecondOrderCone,
    Solution,
    Solver,
    solve_milp,
)
from .types import InvalidProblemError, Sense, Settings, Status


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float, np.number)) and not isinstance(value, bool)


def _merge_model(left: Model | None, right: Model | None) -> Model | None:
    if left is None:
        return right
    if right is None:
        return left
    if left is not right:
        raise InvalidProblemError("cannot combine variables or expressions from different models")
    return left


class Var:
    """Decision variable belonging to a :class:`Model`."""

    def __init__(
        self,
        model: Model,
        index: int,
        lb: float,
        ub: float,
        vtype: str,
        name: str | None,
    ) -> None:
        self._model = model
        self.index = index
        self.lb = float(lb)
        self.ub = float(ub)
        self.vtype = vtype
        self.name = name
        self._value: float | None = None

    @property
    def x(self) -> float | None:
        """Solution value after :meth:`Model.optimize`."""
        return self._value

    def to_lin(self) -> LinExpr:
        return LinExpr({self.index: 1.0}, 0.0, _model=self._model)

    @overload
    def __add__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __add__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __add__(self, other: object) -> LinExpr | QuadExpr:
        return self.to_lin() + other

    @overload
    def __radd__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __radd__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __radd__(self, other: object) -> LinExpr | QuadExpr:
        return self.to_lin() + other

    @overload
    def __sub__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __sub__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __sub__(self, other: object) -> LinExpr | QuadExpr:
        return self.to_lin() - other

    def __rsub__(self, other: object) -> LinExpr:
        if _is_number(other):
            return LinExpr({}, float(other), _model=self._model) - self.to_lin()
        return NotImplemented

    def __neg__(self) -> LinExpr:
        return LinExpr({self.index: -1.0}, 0.0, _model=self._model)

    @overload
    def __mul__(self, other: float | int) -> LinExpr: ...

    @overload
    def __mul__(self, other: Var | LinExpr) -> QuadExpr: ...

    def __mul__(self, other: object) -> LinExpr | QuadExpr:
        return self.to_lin() * other

    @overload
    def __rmul__(self, other: float | int) -> LinExpr: ...

    @overload
    def __rmul__(self, other: Var | LinExpr) -> QuadExpr: ...

    def __rmul__(self, other: object) -> LinExpr | QuadExpr:
        return self.to_lin() * other

    def __truediv__(self, other: object) -> LinExpr:
        return self.to_lin() / other

    def __le__(self, other: object) -> Constr:
        return self.to_lin() <= other

    def __ge__(self, other: object) -> Constr:
        return self.to_lin() >= other

    def __eq__(self, other: object) -> Constr:  # type: ignore[override]
        return self.to_lin() == other

    def __hash__(self) -> int:
        return object.__hash__(self)

    def __repr__(self) -> str:
        label = self.name if self.name is not None else f"x{self.index}"
        return f"Var({label!r}, vtype={self.vtype!r}, lb={self.lb}, ub={self.ub})"


class LinExpr:
    """Affine linear expression ``sum(coeff * x_i) + const``."""

    def __init__(
        self,
        terms: dict[int, float] | None = None,
        const: float = 0.0,
        *,
        _model: Model | None = None,
    ) -> None:
        self.terms: dict[int, float] = {}
        if terms:
            for idx, coeff in terms.items():
                val = float(coeff)
                if val != 0.0:
                    self.terms[idx] = val
        self.const = float(const)
        self._model = _model

    @classmethod
    def coerce(cls, value: object) -> LinExpr:
        if isinstance(value, LinExpr):
            return value
        if isinstance(value, Var):
            return value.to_lin()
        if _is_number(value):
            return cls({}, float(value))
        raise TypeError(f"cannot convert {type(value).__name__} to LinExpr")

    def copy(self) -> LinExpr:
        return LinExpr(dict(self.terms), self.const, _model=self._model)

    @overload
    def __add__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __add__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __add__(self, other: object) -> LinExpr | QuadExpr:
        if isinstance(other, QuadExpr):
            return other + self
        rhs = LinExpr.coerce(other)
        model = _merge_model(self._model, rhs._model)
        terms = dict(self.terms)
        for idx, coeff in rhs.terms.items():
            new = terms.get(idx, 0.0) + coeff
            if new == 0.0:
                terms.pop(idx, None)
            else:
                terms[idx] = new
        return LinExpr(terms, self.const + rhs.const, _model=model)

    @overload
    def __radd__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __radd__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __radd__(self, other: object) -> LinExpr | QuadExpr:
        return self.__add__(other)

    @overload
    def __sub__(self, other: QuadExpr) -> QuadExpr: ...

    @overload
    def __sub__(self, other: Var | LinExpr | float | int) -> LinExpr: ...

    def __sub__(self, other: object) -> LinExpr | QuadExpr:
        if isinstance(other, QuadExpr):
            return (-other) + self
        rhs = LinExpr.coerce(other)
        model = _merge_model(self._model, rhs._model)
        terms = dict(self.terms)
        for idx, coeff in rhs.terms.items():
            new = terms.get(idx, 0.0) - coeff
            if new == 0.0:
                terms.pop(idx, None)
            else:
                terms[idx] = new
        return LinExpr(terms, self.const - rhs.const, _model=model)

    def __rsub__(self, other: object) -> LinExpr:
        return LinExpr.coerce(other) - self

    def __neg__(self) -> LinExpr:
        return LinExpr({k: -v for k, v in self.terms.items()}, -self.const, _model=self._model)

    @overload
    def __mul__(self, other: float | int) -> LinExpr: ...

    @overload
    def __mul__(self, other: Var | LinExpr) -> QuadExpr: ...

    def __mul__(self, other: object) -> LinExpr | QuadExpr:
        if _is_number(other):
            scalar = float(other)
            if scalar == 0.0:
                return LinExpr({}, 0.0, _model=self._model)
            return LinExpr(
                {k: v * scalar for k, v in self.terms.items()},
                self.const * scalar,
                _model=self._model,
            )
        if isinstance(other, (Var, LinExpr)):
            rhs = LinExpr.coerce(other)
            model = _merge_model(self._model, rhs._model)
            quad: dict[tuple[int, int], float] = {}
            for i, a in self.terms.items():
                for j, b in rhs.terms.items():
                    key = (i, j) if i <= j else (j, i)
                    val = quad.get(key, 0.0) + a * b
                    if val == 0.0:
                        quad.pop(key, None)
                    else:
                        quad[key] = val
            lin = (rhs * self.const) + (self * rhs.const) - (self.const * rhs.const)
            return QuadExpr(quad, lin, _model=model)
        return NotImplemented

    @overload
    def __rmul__(self, other: float | int) -> LinExpr: ...

    @overload
    def __rmul__(self, other: Var | LinExpr) -> QuadExpr: ...

    def __rmul__(self, other: object) -> LinExpr | QuadExpr:
        return self.__mul__(other)

    def __truediv__(self, other: object) -> LinExpr:
        if _is_number(other):
            scalar = float(other)
            return LinExpr(
                {k: v / scalar for k, v in self.terms.items()},
                self.const / scalar,
                _model=self._model,
            )
        return NotImplemented

    def __le__(self, other: object) -> Constr:
        diff = self - LinExpr.coerce(other)
        return Constr(diff.terms, -math.inf, -diff.const, _model=diff._model)

    def __ge__(self, other: object) -> Constr:
        diff = self - LinExpr.coerce(other)
        return Constr(diff.terms, -diff.const, math.inf, _model=diff._model)

    def __eq__(self, other: object) -> Constr:  # type: ignore[override]
        diff = self - LinExpr.coerce(other)
        return Constr(diff.terms, -diff.const, -diff.const, _model=diff._model)

    def __bool__(self) -> bool:
        raise TypeError("cannot convert LinExpr to bool")


class QuadExpr:
    """Quadratic expression ``sum(q_{ij} x_i x_j) + lin``."""

    def __init__(
        self,
        quad: dict[tuple[int, int], float] | None = None,
        lin: LinExpr | None = None,
        *,
        _model: Model | None = None,
    ) -> None:
        self.quad: dict[tuple[int, int], float] = {}
        if quad:
            for (i, j), coeff in quad.items():
                val = float(coeff)
                if val != 0.0:
                    key = (i, j) if i <= j else (j, i)
                    self.quad[key] = self.quad.get(key, 0.0) + val
        self.lin = LinExpr(_model=_model) if lin is None else lin
        self._model = _merge_model(_model, self.lin._model)

    def __add__(self, other: object) -> QuadExpr:
        if isinstance(other, QuadExpr):
            model = _merge_model(self._model, other._model)
            quad = dict(self.quad)
            for key, coeff in other.quad.items():
                new = quad.get(key, 0.0) + coeff
                if new == 0.0:
                    quad.pop(key, None)
                else:
                    quad[key] = new
            lin = self.lin + other.lin
            return QuadExpr(quad, lin, _model=model)
        rhs = LinExpr.coerce(other)
        model = _merge_model(self._model, rhs._model)
        lin = self.lin + rhs
        return QuadExpr(dict(self.quad), lin, _model=model)

    def __radd__(self, other: object) -> QuadExpr:
        return self.__add__(other)

    def __sub__(self, other: object) -> QuadExpr:
        if isinstance(other, QuadExpr):
            return self + (-other)
        return self + (-LinExpr.coerce(other))

    def __rsub__(self, other: object) -> QuadExpr:
        return (-self) + other

    def __neg__(self) -> QuadExpr:
        return QuadExpr({k: -v for k, v in self.quad.items()}, -self.lin, _model=self._model)

    def __mul__(self, other: object) -> QuadExpr:
        if _is_number(other):
            scalar = float(other)
            if scalar == 0.0:
                return QuadExpr(_model=self._model)
            lin = self.lin * scalar
            return QuadExpr({k: v * scalar for k, v in self.quad.items()}, lin, _model=self._model)
        return NotImplemented

    def __rmul__(self, other: object) -> QuadExpr:
        return self.__mul__(other)


class Constr:
    """Linear constraint ``lower <= sum(a_i * x_i) <= upper``."""

    def __init__(
        self,
        terms: dict[int, float],
        lower: float,
        upper: float,
        name: str | None = None,
        *,
        _model: Model | None = None,
    ) -> None:
        self.terms = dict(terms)
        self.lower = float(lower)
        self.upper = float(upper)
        self.name = name
        self._model = _model
        self._row_index: int | None = None
        self._dual: float | None = None

    @property
    def dual(self) -> float | None:
        """Dual multiplier after an optimal continuous :meth:`Model.optimize`."""
        return self._dual

    def __bool__(self) -> bool:
        raise TypeError(
            "cannot evaluate a jkopt constraint as a bool; "
            "for range constraints use model.add_range(lb, expr, ub)"
        )

    def __repr__(self) -> str:
        return f"Constr(row={self._row_index}, name={self.name!r}, lower={self.lower}, upper={self.upper})"


def quicksum(terms: Iterable[object]) -> LinExpr | QuadExpr:
    """Sum an iterable of variables, numbers, linear, or quadratic expressions."""
    total: LinExpr | QuadExpr = LinExpr()
    for term in terms:
        total = total + term  # type: ignore[operator]
    return total


def _triplets_to_csr(
    num_rows: int,
    num_cols: int,
    triplets: list[tuple[int, int, float]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows: list[dict[int, float]] = [{} for _ in range(num_rows)]
    for r, c, v in triplets:
        if v != 0.0:
            rows[r][c] = rows[r].get(c, 0.0) + v
    row_ptr = np.zeros(num_rows + 1, dtype=np.int64)
    col_idx: list[int] = []
    values: list[float] = []
    for r, row in enumerate(rows):
        for c in sorted(row):
            v = row[c]
            if v != 0.0:
                col_idx.append(c)
                values.append(v)
        row_ptr[r + 1] = len(col_idx)
    return (
        row_ptr,
        np.asarray(col_idx, dtype=np.int64),
        np.asarray(values, dtype=np.float64),
    )


class Model:
    """High-level builder for LP, MILP, convex QP, and SOCP models."""

    def __init__(self, name: str = "") -> None:
        self.name = name
        self._vars: list[Var] = []
        self._obj_linear: list[float] = []
        self._obj_quad: dict[tuple[int, int], float] = {}
        self._obj_offset: float = 0.0
        self._sense: Sense = Sense.MINIMIZE
        self._constrs: list[Constr] = []
        self._indicators: list[Indicator] = []
        self._cones: list[SecondOrderCone] = []
        self._last_solution: Solution | MilpSolution | None = None

    @property
    def num_vars(self) -> int:
        return len(self._vars)

    @property
    def num_constrs(self) -> int:
        return len(self._constrs)

    @property
    def last_solution(self) -> Solution | MilpSolution | None:
        return self._last_solution

    def _check_owner(self, owner: Model | None, *, what: str) -> None:
        if owner is not None and owner is not self:
            raise InvalidProblemError(f"{what} belongs to a different model")

    def _invalidate_solution(self) -> None:
        self._last_solution = None
        for v in self._vars:
            v._value = None
        for c in self._constrs:
            c._dual = None

    def add_var(
        self,
        lb: float = 0.0,
        ub: float = math.inf,
        obj: float = 0.0,
        vtype: str = "C",
        name: str | None = None,
    ) -> Var:
        """Add a continuous (``'C'``), integer (``'I'``), or binary (``'B'``) variable."""
        vtype_u = vtype.upper()
        if vtype_u not in ("C", "I", "B"):
            raise InvalidProblemError(f"invalid vtype {vtype!r}; expected 'C', 'I', or 'B'")
        lb_f = float(lb)
        ub_f = float(ub)
        if math.isnan(lb_f) or math.isnan(ub_f):
            raise InvalidProblemError("variable bounds must not be NaN")
        if lb_f > ub_f:
            raise InvalidProblemError(f"lower bound {lb_f} exceeds upper bound {ub_f}")
        if vtype_u == "B":
            if lb_f > 1.0 or ub_f < 0.0:
                raise InvalidProblemError(
                    f"binary variable bounds [{lb_f}, {ub_f}] do not intersect [0, 1]"
                )
            lb_f = max(0.0, lb_f)
            ub_f = min(1.0, ub_f)
        self._invalidate_solution()
        var = Var(self, len(self._vars), lb_f, ub_f, vtype_u, name)
        self._vars.append(var)
        self._obj_linear.append(float(obj))
        return var

    @overload
    def add_vars(
        self,
        indices: int,
        *,
        lb: float = 0.0,
        ub: float = math.inf,
        obj: float = 0.0,
        vtype: str = "C",
        name: str | None = None,
    ) -> list[Var]: ...

    @overload
    def add_vars(
        self,
        indices: Iterable[object],
        *,
        lb: float = 0.0,
        ub: float = math.inf,
        obj: float = 0.0,
        vtype: str = "C",
        name: str | None = None,
    ) -> dict[object, Var]: ...

    def add_vars(
        self,
        indices: int | Iterable[object],
        *,
        lb: float = 0.0,
        ub: float = math.inf,
        obj: float = 0.0,
        vtype: str = "C",
        name: str | None = None,
    ) -> list[Var] | dict[object, Var]:
        """Add a list or dict of variables with shared bounds and type."""
        if isinstance(indices, int) and not isinstance(indices, bool):
            return [
                self.add_var(
                    lb=lb,
                    ub=ub,
                    obj=obj,
                    vtype=vtype,
                    name=None if name is None else f"{name}[{i}]",
                )
                for i in range(indices)
            ]
        if isinstance(indices, bool):
            raise InvalidProblemError("indices must be an int or iterable, not bool")
        keys = list(indices)
        seen: set[object] = set()
        for key in keys:
            if key in seen:
                raise InvalidProblemError(f"duplicate variable key {key!r}")
            seen.add(key)
        return {
            key: self.add_var(
                lb=lb,
                ub=ub,
                obj=obj,
                vtype=vtype,
                name=None if name is None else f"{name}[{key}]",
            )
            for key in keys
        }

    def add_constr(self, constr: Constr, name: str | None = None) -> Constr:
        """Add a linear constraint created via ``<=``, ``>=``, or ``==``."""
        if not isinstance(constr, Constr):
            raise TypeError(f"expected Constr, got {type(constr).__name__}")
        self._check_owner(constr._model, what="constraint")
        self._invalidate_solution()
        constr.name = name if name is not None else constr.name
        constr._model = self
        constr._row_index = len(self._constrs)
        self._constrs.append(constr)
        return constr

    def add_range(
        self,
        lower: float,
        expr: Var | LinExpr | float,
        upper: float,
        name: str | None = None,
    ) -> Constr:
        """Add a two-sided range constraint ``lower <= expr <= upper``."""
        lin = LinExpr.coerce(expr)
        self._check_owner(lin._model, what="expression")
        return self.add_constr(
            Constr(
                lin.terms,
                float(lower) - lin.const,
                float(upper) - lin.const,
                _model=self,
            ),
            name=name,
        )

    def add_indicator(
        self,
        bin_var: Var,
        value: bool,
        constr: Constr,
        name: str | None = None,
    ) -> Constr:
        """Add a constraint enforced only when binary variable ``bin_var == value``."""
        self._check_owner(bin_var._model, what="indicator variable")
        self._check_owner(constr._model, what="indicator constraint")
        if bin_var.vtype != "B":
            raise InvalidProblemError("indicator variable must have vtype='B'")
        self._invalidate_solution()
        row_constr = Constr(constr.terms, -math.inf, math.inf, name=name, _model=self)
        row_constr._row_index = len(self._constrs)
        self._constrs.append(row_constr)
        self._indicators.append(
            Indicator(
                row=row_constr._row_index,
                column=bin_var.index,
                value=bool(value),
                lower=constr.lower,
                upper=constr.upper,
            )
        )
        return row_constr

    def add_soc(
        self,
        upper: Var | LinExpr | float,
        vector: Sequence[Var | LinExpr | float],
        name: str | None = None,
    ) -> SecondOrderCone:
        """Add a second-order cone constraint ``||vector||_2 <= upper``."""
        entries = [LinExpr.coerce(upper), *(LinExpr.coerce(v) for v in vector)]
        for entry in entries:
            self._check_owner(entry._model, what="SOC expression")
        if len(entries) < 2:
            raise InvalidProblemError("second-order cone requires at least one vector entry")
        self._invalidate_solution()
        first_row = len(self._constrs)
        offsets: list[float] = []
        for idx, entry in enumerate(entries):
            row_name = None if name is None else f"{name}[{idx}]"
            c = Constr(entry.terms, -math.inf, math.inf, name=row_name, _model=self)
            c._row_index = len(self._constrs)
            self._constrs.append(c)
            offsets.append(entry.const)
        cone = SecondOrderCone(first_row, offsets)
        self._cones.append(cone)
        return cone

    def set_objective(
        self,
        expr: Var | LinExpr | QuadExpr | float,
        sense: Sense | str = Sense.MINIMIZE,
    ) -> None:
        if isinstance(expr, QuadExpr):
            self._check_owner(expr._model, what="objective")
            lin = expr.lin
            quad = dict(expr.quad)
        else:
            lin = LinExpr.coerce(expr)
            self._check_owner(lin._model, what="objective")
            quad = {}
        self._invalidate_solution()
        self._sense = Sense(sense)
        self._obj_linear = [0.0] * len(self._vars)
        self._obj_quad = quad
        self._obj_offset = lin.const
        for idx, coeff in lin.terms.items():
            self._obj_linear[idx] = coeff

    def minimize(
        self,
        expr: Var | LinExpr | QuadExpr | float | None = None,
        *,
        settings: Settings | None = None,
        method: str = "auto",
        node_limit: int = 10_000,
    ) -> Solution | MilpSolution:
        """Minimize ``expr`` (or current objective if omitted) and solve."""
        if expr is not None:
            self.set_objective(expr, Sense.MINIMIZE)
        else:
            self._sense = Sense.MINIMIZE
        return self.optimize(settings=settings, method=method, node_limit=node_limit)

    def maximize(
        self,
        expr: Var | LinExpr | QuadExpr | float | None = None,
        *,
        settings: Settings | None = None,
        method: str = "auto",
        node_limit: int = 10_000,
    ) -> Solution | MilpSolution:
        """Maximize ``expr`` (or current objective if omitted) and solve."""
        if expr is not None:
            self.set_objective(expr, Sense.MAXIMIZE)
        else:
            self._sense = Sense.MAXIMIZE
        return self.optimize(settings=settings, method=method, node_limit=node_limit)

    def build_problem(self) -> tuple[Problem, list[int], list[Indicator]]:
        """Compile this model into ``(Problem, integer_columns, indicators)``."""
        n = len(self._vars)
        m = len(self._constrs)
        triplets: list[tuple[int, int, float]] = []
        row_lo = np.empty(m, dtype=np.float64)
        row_hi = np.empty(m, dtype=np.float64)
        for r, constr in enumerate(self._constrs):
            row_lo[r] = constr.lower
            row_hi[r] = constr.upper
            for c, val in constr.terms.items():
                triplets.append((r, c, val))
        a_csr = _triplets_to_csr(m, n, triplets)

        q_csr = None
        if self._obj_quad:
            # Convert sum_{i<=j} q_{ij} x_i x_j into 0.5 * x^T Q x with symmetric Q.
            q_triplets: list[tuple[int, int, float]] = []
            for (i, j), coeff in self._obj_quad.items():
                if i == j:
                    q_triplets.append((i, i, 2.0 * coeff))
                else:
                    q_triplets.append((i, j, coeff))
                    q_triplets.append((j, i, coeff))
            q_csr = _triplets_to_csr(n, n, q_triplets)

        var_lo = np.array([v.lb for v in self._vars], dtype=np.float64)
        var_hi = np.array([v.ub for v in self._vars], dtype=np.float64)
        problem = Problem(
            self._obj_linear,
            a_csr,
            row_lo,
            row_hi,
            var_lo,
            var_hi,
            sense=self._sense,
            offset=self._obj_offset,
            quadratic=q_csr,
            cones=self._cones or None,
        )
        integer_cols = [v.index for v in self._vars if v.vtype in ("I", "B")]
        return problem, integer_cols, list(self._indicators)

    def optimize(
        self,
        *,
        settings: Settings | None = None,
        method: str = "auto",
        node_limit: int = 10_000,
    ) -> Solution | MilpSolution:
        """Build and solve the model, updating ``var.x`` and ``constr.dual``."""
        self._invalidate_solution()
        problem, int_cols, indicators = self.build_problem()
        if int_cols or indicators:
            if method not in ("auto", "milp"):
                raise InvalidProblemError(
                    f"method {method!r} is not supported for MILP models; use 'auto' or 'milp'"
                )
            sol: Solution | MilpSolution = solve_milp(
                problem,
                int_cols,
                indicators or None,
                settings=settings,
                node_limit=node_limit,
            )
            self._last_solution = sol
            if sol.incumbent is not None:
                x = sol.incumbent.x
                for v in self._vars:
                    v._value = float(x[v.index])
            return sol

        solver = Solver(problem, settings=settings, method=method)
        sol = solver.solve()
        self._last_solution = sol
        if sol.status == Status.OPTIMAL:
            x = sol.x
            y = sol.y
            for v in self._vars:
                v._value = float(x[v.index])
            for c in self._constrs:
                c._dual = None if c._row_index is None else float(y[c._row_index])
        return sol

    def val(self, var: Var) -> float:
        """Return the solved value of ``var``."""
        self._check_owner(var._model, what="variable")
        if var._value is None:
            raise InvalidProblemError("model has not produced a solution yet")
        return var._value

    def vals(self, variables: Iterable[Var]) -> list[float]:
        """Return the solved values for an iterable of variables."""
        return [self.val(v) for v in variables]
