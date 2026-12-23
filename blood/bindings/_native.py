"""NumPy ownership and Python session interface for the Blood array ABI."""

from __future__ import annotations

import copy
import ctypes as ct
import json
import math
import re
import threading
import weakref
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from . import _abi
from ._buffers import SolverCache, _lib

_MAX = 2**64 - 1
_METHODS = ("auto", "pdhg", "simplex", "direct", "hsd", "milp")
_STATUS = (
    "optimal",
    "infeasible",
    "unbounded",
    "iteration_limit",
    "time_limit",
    "node_limit",
    "interrupted",
    "numerical_error",
    "device_error",
)


def has_direct():
    return hasattr(_lib, "jkopt_sensitivity")


_lib.jkopt_device_present.argtypes = [ct.c_uint64]
_lib.jkopt_device_present.restype = ct.c_int32


def has_wgpu():
    return bool(_lib.jkopt_device_present(1))


def has_cuda():
    return bool(_lib.jkopt_device_present(2))


def _vector(data, length=None, dtype=np.float64, finite=False):
    arr = np.array(data, dtype=dtype, copy=True, order="C")
    if arr.ndim != 1 or (length is not None and len(arr) != length):
        raise ValueError(f"expected a vector of length {length}, got {arr.shape}")
    if finite and not np.isfinite(arr).all():
        raise ValueError("all entries must be finite")
    return np.frombuffer(arr.tobytes(), dtype=arr.dtype)


def _bounds(lo, hi, length):
    lo = _vector(lo, length)
    hi = _vector(hi, length)
    if not ((lo <= hi) & (lo < math.inf) & (hi > -math.inf)).all():
        raise ValueError("invalid lower or upper bounds")
    return lo, hi


def _csr(ptr, idx, vals, rows, cols):
    ptr = _vector(ptr, rows + 1, np.int64)
    idx = _vector(idx, dtype=np.int64)
    vals = _vector(vals, len(idx), finite=True)
    if (
        ptr[0] != 0
        or ptr[-1] != len(idx)
        or (ptr[1:] < ptr[:-1]).any()
        or (idx < 0).any()
        or (idx >= cols).any()
    ):
        raise ValueError("invalid CSR pointers or column indices")
    unordered = idx[1:] <= idx[:-1]
    boundaries = ptr[1:-1]
    unordered[boundaries[(boundaries > 0) & (boundaries < len(idx))] - 1] = False
    if unordered.any():
        raise ValueError("CSR columns must increase strictly within each row")
    return _vector(ptr, dtype=np.uint64), _vector(idx, dtype=np.uint64), vals


class SecondOrderCone:
    def __init__(self, first_row, offset):
        self.offset = _vector(offset, finite=True)
        self.dim = len(self.offset)
        self.first_row = first_row
        if first_row < 0 or self.dim < 2:
            raise ValueError("invalid cone row range")


@dataclass(frozen=True)
class Indicator:
    row: int
    column: int
    value: bool
    lower: float
    upper: float


class _ArrayField:
    """Expose independent ndarray metadata over immutable storage."""

    def __set_name__(self, owner, name):
        self.name = "_" + name

    def __get__(self, instance, owner):
        if instance is None:
            return self
        return getattr(instance, self.name).view()

    def __set__(self, instance, value):
        setattr(instance, self.name, value)


class Problem:
    """Own contiguous model data so in-flight ctypes calls cannot lose their inputs."""

    objective = _ArrayField()
    row_lower = _ArrayField()
    row_upper = _ArrayField()
    var_lower = _ArrayField()
    var_upper = _ArrayField()

    def __init__(
        self,
        sense,
        objective,
        row_ptr,
        col_idx,
        values,
        row_lower,
        row_upper,
        var_lower,
        var_upper,
        *,
        offset=0.0,
        q_row_ptr=None,
        q_col_idx=None,
        q_values=None,
        cones=None,
    ):
        sense = {"min": "minimize", "max": "maximize"}.get(sense, sense)
        if sense not in ("minimize", "maximize") or not math.isfinite(offset):
            raise ValueError("invalid objective sense or offset")
        self.sense, self.offset = sense, offset
        self.objective = _vector(objective, finite=True)
        self.num_vars, self.num_rows = n, m = len(self.objective), len(row_lower)
        self.row_ptr, self.col_idx, self.values = _csr(row_ptr, col_idx, values, m, n)
        self.cones = tuple(sorted(cones or (), key=lambda c: c.first_row))
        self.num_cones = len(self.cones)
        self.set_rows(row_lower, row_upper)
        self.var_lower, self.var_upper = _bounds(var_lower, var_upper, n)
        if q_row_ptr is None and q_col_idx is None and q_values is None:
            self.q_row_ptr = self.q_col_idx = np.empty(0, np.uint64)
            self.q_values = np.empty(0)
        elif any(v is None for v in (q_row_ptr, q_col_idx, q_values)):
            raise ValueError("provide all three quadratic CSR arrays")
        else:
            self.q_row_ptr, self.q_col_idx, self.q_values = _csr(
                q_row_ptr, q_col_idx, q_values, n, n
            )
        self.has_quadratic = len(self.q_values) > 0
        if self.has_quadratic and _abi.jkopt_check_hessian(
            self.q_row_ptr, self.q_col_idx, self.q_values,
            -1 if self.sense == "maximize" else 1,
        ):
            raise ValueError("invalid symmetric Hessian for this objective")

    def set_rows(self, lower, upper):
        lower, upper = _bounds(lower, upper, self.num_rows)
        end = 0
        for cone in self.cones:
            start = cone.first_row
            if start < end or start + cone.dim > self.num_rows:
                raise ValueError("overlapping or out-of-range cone")
            end = start + cone.dim
            if (
                np.isfinite(lower[start:end]).any()
                or np.isfinite(upper[start:end]).any()
            ):
                raise ValueError("cone rows require free bounds")
        self.row_lower, self.row_upper = lower, upper

    def objective_value(self, x):
        x = _vector(x, self.num_vars, finite=True)
        value = self.offset + self.objective @ x
        if self.has_quadratic:
            rows = np.repeat(x, np.diff(self.q_row_ptr).astype(np.intp))
            value += 0.5 * (self.q_values @ (rows * x[self.q_col_idx]))
        return float(value)

    def arrays(self):
        return (
            self.objective,
            self.row_ptr,
            self.col_idx,
            self.values,
            self.row_lower,
            self.row_upper,
            self.var_lower,
            self.var_upper,
            self.q_row_ptr,
            self.q_col_idx,
            self.q_values,
        )


@dataclass(frozen=True)
class Progress:
    iterations: int = 0
    nodes: int = 0
    incumbent: float | None = None
    best_bound: float | None = None


class _Progress(ct.Structure):
    _fields_ = [
        ("iterations", ct.c_uint64),
        ("nodes", ct.c_uint64),
        ("incumbent", ct.c_double),
        ("best_bound", ct.c_double),
    ]


class Control:
    """Own a cancellable native handle independent of the session's solve lock."""

    def __init__(self):
        handle = ct.c_void_p()
        if _lib.jkopt_control_new(ct.byref(handle)) or not handle.value:
            raise RuntimeError("could not create native solver control")
        self._handle = handle
        self._event = threading.Event()
        free = _lib.jkopt_control_free
        free.restype = None
        weakref.finalize(self, free, self._handle)

    def cancel(self):
        if _lib.jkopt_control_cancel(self._handle):
            raise RuntimeError("cancellation failed")
        self._event.set()

    def reset(self):
        if _lib.jkopt_control_reset(self._handle):
            raise RuntimeError("reset failed")
        self._event.clear()

    def is_cancelled(self):
        return self._event.is_set()

    def progress(self):
        p = _Progress()
        if _lib.jkopt_control_progress(self._handle, ct.byref(p)):
            raise RuntimeError("progress unavailable")
        return Progress(
            p.iterations, p.nodes, _optional(p.incumbent), _optional(p.best_bound)
        )


@dataclass(frozen=True)
class Residuals:
    primal: float
    dual: float
    gap: float


def _exact(array):
    return [Fraction(v) if isinstance(v, int) else Fraction.from_float(float(v)) for v in array]


def _wide_integers(words):
    """Read little-endian 32-bit words with a signed top word."""
    return [
        int(a) + (int(b) << 32) + (int(c) << 64) + (int(d) << 96)
        for a, b, c, d in words.reshape(-1, 4)
    ]


def _box_infimum(costs, lower, upper):
    total = Fraction()
    for c, lo, hi in zip(costs, lower, upper, strict=True):
        if c:
            bound = lo if c > 0 else hi
            if not math.isfinite(bound):
                return -math.inf
            total += c * Fraction.from_float(float(bound))
    return total


@dataclass(frozen=True)
class Certificate:
    kind: str
    y: np.ndarray | None = None
    feasible: np.ndarray | None = None
    direction: np.ndarray | None = None
    numerators: np.ndarray | None = None
    denominator: int = 1

    def verify(self, problem):
        """Check strict separation, including implied bounds for linear problems."""
        p = problem
        if p.has_quadratic or (p.num_cones and self.kind != "infeasible"):
            return False
        rows = [range(int(a), int(b)) for a, b in zip(p.row_ptr[:-1], p.row_ptr[1:])]
        values = _exact(p.values)
        if self.kind == "infeasible":
            if (
                self.y is None
                or len(self.y) != p.num_rows
                or not np.isfinite(self.y).all()
            ):
                return False
            if not p.num_cones and _abi.jkopt_verify_infeasible(
                p.row_ptr, p.col_idx, p.values, p.row_lower, p.row_upper,
                p.var_lower, p.var_upper, np.empty(0), np.ascontiguousarray(self.y, dtype=np.float64),
            ) == 1:
                return True
            y = _exact(self.y)
            costs = [Fraction()] * p.num_vars
            for i, row in enumerate(rows):
                for k in row:
                    costs[p.col_idx[k]] -= y[i] * values[k]
            offset = Fraction()
            for cone in p.cones:
                start = cone.first_row
                end = start + cone.dim
                radius = y[start]
                if radius < 0 or radius**2 < sum(v**2 for v in y[start + 1:end]):
                    return False
                offset += sum(v * b for v, b in zip(y[start:end], _exact(cone.offset)))
                y[start:end] = [Fraction()] * cone.dim
            return (
                _box_infimum(y, p.row_lower, p.row_upper) - offset
                + _box_infimum(costs, p.var_lower, p.var_upper)
            ) > 0
        if self.kind != "unbounded":
            return False
        for ray, point in enumerate((self.feasible, self.direction)):
            if (
                point is None
                or len(point) != p.num_vars
                or not all(math.isfinite(v) for v in point)
            ):
                return False
            x = _exact(point)
            if not ray and self.numerators is not None:
                if (
                    self.denominator < 1 or len(self.numerators) != len(x)
                    or not all(math.isfinite(v) for v in self.numerators)
                    or not np.array_equal(self.feasible, self.numerators / self.denominator)
                ):
                    return False
                x = [v / self.denominator for v in _exact(self.numerators)]
            if ray:
                slope = sum(c * v for c, v in zip(_exact(p.objective), x))
                if (slope if p.sense == "minimize" else -slope) >= 0:
                    return False
            ax = [sum(values[k] * x[p.col_idx[k]] for k in row) for row in rows]
            for data, low, high in (
                (x, p.var_lower, p.var_upper),
                (ax, p.row_lower, p.row_upper),
            ):
                for value, lo, hi in zip(data, low, high):
                    if math.isfinite(lo) and value < (0 if ray else float(lo)):
                        return False
                    if math.isfinite(hi) and value > (0 if ray else float(hi)):
                        return False
        return True


@dataclass(frozen=True)
class Solution:
    status: str
    x: np.ndarray
    y: np.ndarray
    objective: float
    dual_objective: float
    residuals: Residuals
    iterations: int
    restarts: int
    solve_time: float
    certificate: Certificate | None


@dataclass(frozen=True)
class Incumbent:
    x: np.ndarray
    objective: float
    violation: float


@dataclass(frozen=True)
class MilpSolution:
    status: str
    incumbent: Incumbent | None
    first_incumbent_time: float | None
    best_bound: float | None
    gap: float | None
    nodes: int
    iterations: int
    solve_time: float
    method: str = "branch_and_bound"


def _optional(value):
    return None if math.isnan(value) else float(value)


class Solver:
    def __init__(
        self,
        problem,
        *,
        method="auto",
        device="cpu",
        precision="f64",
        tolerance=1e-4,
        iteration_limit=_MAX,
        time_limit=None,
        check_every=64,
        threads=1,
        control=None,
    ):
        self._problem = copy.copy(problem)
        if (
            (method in ("lp", "simplex") and (problem.has_quadratic or problem.cones))
            or (method == "qp" and (not problem.has_quadratic or problem.cones))
            or (method == "socp" and not problem.cones)
            or (method == "direct" and problem.cones)
        ):
            raise ValueError(f"{method} is incompatible with this problem")
        if (problem.has_quadratic or problem.cones) and (threads != 1 or ":" in device):
            raise ValueError("quadratic and conic problems require a single device and thread")
        if method in ("direct", "simplex") and (
            precision != "f64" or threads != 1 or device != "cpu"
        ):
            raise ValueError(f"{method} requires one CPU thread and f64")
        if method in ("lp", "qp", "socp"):
            method = "auto"
        if method == "auto" and (
            precision == "f32" or threads > 1 or device != "cpu"
        ):
            method = "pdhg"
        if method not in _METHODS or precision not in ("f32", "f64"):
            raise ValueError("unsupported method or precision")
        if not (
            math.isfinite(tolerance)
            and tolerance > 0
            and 0 <= iteration_limit <= _MAX
            and 0 < check_every < 2**32
            and 0 < threads <= _MAX
        ):
            raise ValueError("invalid iteration, thread, or tolerance setting")
        if time_limit is not None and not 0 <= time_limit < 2**64:
            raise ValueError("time limit out of range")
        if control is not None and not isinstance(control, Control):
            raise ValueError("expected jkopt.Control")
        grid = (1, 1)
        if ":" in device:
            match = re.fullmatch(r"(cpu|cuda):([1-9][0-9]*)x([1-9][0-9]*)", device)
            if not match:
                raise ValueError(f"unavailable device {device!r}")
            device = match[1]
            grid = tuple(map(int, match.groups()[1:]))
            if grid[0] > problem.num_rows or grid[1] > problem.num_vars or threads != 1:
                raise ValueError("invalid device grid")
        if device not in ("cpu", "wgpu", "cuda"):
            raise ValueError(f"unavailable device {device!r}")
        if method == "milp" and (precision != "f64" or grid != (1, 1)):
            raise ValueError("MILP requires f64 and a single device")
        if device == "wgpu" and not has_wgpu():
            raise ValueError("wgpu driver unavailable")
        if device == "wgpu" and method != "milp" and precision != "f32":
            raise ValueError("wgpu requires its native driver and f32 precision")
        if device == "cuda" and not has_cuda():
            raise ValueError("CUDA driver unavailable")
        if device != "cpu" and (method not in ("pdhg", "milp") or threads != 1):
            raise ValueError("GPU iteration requires PDHG or fixed-charge flow and one host thread")
        self._config = np.array(
            [
                _METHODS.index(method),
                problem.sense == "maximize",
                iteration_limit,
                10_000,
                check_every,
                threads,
                precision == "f32",
                *grid,
                control._handle.value if control else 0,
                ("cpu", "wgpu", "cuda").index(device),
            ],
            dtype=np.uint64,
        )
        self._params = np.array(
            [tolerance, math.inf if time_limit is None else time_limit, problem.offset],
            dtype=np.float64,
        )
        self._control = control
        self._warm = np.empty(0)
        self._basis = None
        self._lock = threading.RLock()
        self._cache = None
        if method == "simplex":
            self._update_basis(0)
        if method in ("direct", "simplex") or (method == "auto" and not problem.cones):
            self._cache = SolverCache()

    def problem(self):
        with self._lock:
            return copy.copy(self._problem)

    def set_objective(self, objective):
        with self._lock:
            self._problem.objective = _vector(
                objective, self._problem.num_vars, finite=True
            )

    def set_row_bounds(self, lower, upper):
        with self._lock:
            self._problem.set_rows(lower, upper)

    def set_var_bounds(self, lower, upper):
        with self._lock:
            p = self._problem
            p.var_lower, p.var_upper = _bounds(lower, upper, p.num_vars)

    def warm_start(self, x, y):
        with self._lock:
            p = self._problem
            self._warm = np.concatenate(
                (
                    _vector(x, p.num_vars, finite=True),
                    _vector(y, p.num_rows, finite=True),
                )
            )

            if self._basis is not None:
                self._update_basis(1)

    def _update_basis(self, mode):
        p = self._problem
        out = (
            np.zeros(p.num_vars + p.num_rows, dtype=np.uint8)
            if self._basis is None else self._basis.copy()
        )
        cost = -p.objective if p.sense == "maximize" else p.objective
        count = _abi.jkopt_basis(
            mode, self._config, self._params[1], cost, *p.arrays()[1:8], self._warm, out
        )
        if count < 0:
            raise ValueError("invalid simplex basis input")
        self._basis = out
        return count

    def basis(self):
        with self._lock:
            if self._basis is None:
                return None
            labels = ("basic", "lower", "upper", "free")
            basis = [labels[v] for v in self._basis]
            n = self._problem.num_vars
            return basis[:n], basis[n:]

    def crossover(self, **settings):
        with self._lock:
            simplex = Solver(self._problem, method="simplex", **settings)
            simplex._warm = self._warm
            steps = 0
            if self._basis is not None:
                simplex._basis = self._basis
            elif self._warm.size and settings.get("time_limit") != 0:
                steps = simplex._update_basis(2)
            self._config, self._params = simplex._config, simplex._params
            self._warm, self._basis, self._control = (
                simplex._warm,
                simplex._basis,
                simplex._control,
            )
            if self._cache is None:
                self._cache = simplex._cache
            return steps

    def solve(self):
        with self._lock:
            return self._run((), ())

    def _run(self, integers, indicators):
        p = self._problem
        n, m = p.num_vars, p.num_rows
        cones = np.array(
            [v for c in p.cones for v in (c.first_row, c.dim, *c.offset)],
            dtype=np.float64,
        )
        rules = np.array(
            [
                v
                for i in indicators
                for v in (i.row, i.column, i.value, i.lower, i.upper)
            ],
            dtype=np.float64,
        )
        ints = np.array(integers, dtype=np.uint64)
        wide = self._config[0] in (0, 2, 4) and not p.has_quadratic and not p.num_cones
        out = np.zeros(14 + n + m + max(8 * n + 4 if wide else 2 * n, n + m))
        args = (
            self._config,
            self._params,
            *p.arrays(),
            ints,
            rules,
            cones,
            self._warm,
            out,
        )
        if self._cache is None:
            err = _abi.jkopt_solve_arrays(*args)
        else:
            sides = np.empty(0, dtype=np.uint8) if self._basis is None else self._basis
            err = _abi.jkopt_solve_session_arrays(self._cache, sides, *args)
        if err == 2:
            raise ValueError("invalid problem or solver settings")
        if err == 3:
            raise ValueError("requested solver or device configuration unavailable")
        if err:
            raise RuntimeError(f"Blood solver failed with status {err}")
        out.flags.writeable = False
        status = _STATUS[int(out[0])]
        x = out[14 : 14 + n]
        y = out[14 + n : 14 + n + m]
        rest = out[14 + n + m :]
        if self._config[0] == 5:
            if status == "unbounded":
                status = "unbounded_relaxation"
            incumbent = Incumbent(x, float(out[1]), float(out[3])) if out[11] else None
            return MilpSolution(
                status,
                incumbent,
                _optional(out[10]),
                _optional(out[2]),
                _optional(out[5]),
                int(out[9]),
                int(out[6]),
                float(out[8]),
                ("branch_and_bound", "presolve", "fixed_charge_flow(cpu)",
                 "binary_packing", "bin_packing", "quadratic_assignment",
                 "fixed_charge_flow(wgpu)", "fixed_charge_flow(cuda)")[int(out[4])],
            )
        cert = None
        if out[12] == 1:
            cert = Certificate("infeasible", y=rest[:m])
        elif out[12] == 2:
            cert = Certificate(
                "unbounded", feasible=rest[:n], direction=rest[n : 2 * n]
            )
        elif out[12] == 3:
            cert = Certificate(
                "unbounded", feasible=rest[:n] / out[13], direction=rest[n : 2 * n],
                numerators=rest[:n], denominator=int(out[13]),
            )
        elif out[12] == 4:
            q, *entries = _wide_integers(rest[:8 * n + 4])
            numerators = np.asarray(entries[:n], dtype=object)
            cert = Certificate(
                "unbounded", feasible=np.asarray(numerators / q, dtype=np.float64),
                direction=np.asarray(entries[n:], dtype=object), numerators=numerators, denominator=q,
            )
        if out[12] == 0 and out[13] == 1:
            self._basis = rest[: n + m].astype(np.uint8)
            self._basis[self._basis == 4] = 1
        if (
            self._config[0] in (0, 1, 2, 3)
            and out[11]
            and status in ("optimal", "iteration_limit", "time_limit", "interrupted")
        ):
            self._warm = out[14 : 14 + n + m]
        return Solution(
            status,
            x,
            y,
            float(out[1]),
            float(out[2]),
            Residuals(*map(float, out[3:6])),
            int(out[6]),
            int(out[7]),
            float(out[8]),
            cert,
        )


def solve_milp(
    problem, integer_columns, indicators=None, *, node_limit=10_000, **settings
):
    integer_columns = tuple(dict.fromkeys(integer_columns))
    if not 0 <= node_limit <= _MAX or any(
        not 0 <= i < problem.num_vars for i in integer_columns
    ):
        raise ValueError("invalid node limit or integer column")
    if settings.get("tolerance", 1e-4) >= 1:
        raise ValueError("MILP tolerance must be between zero and one")
    solver = Solver(problem, method="milp", **settings)
    solver._config[3] = node_limit
    return solver._run(integer_columns, indicators or ())


@dataclass(frozen=True)
class MpsModel:
    name: str
    problem: Problem
    row_names: list[str]
    column_names: list[str]
    integer_columns: list[int]
    indicators: list[Indicator]

    def solve_milp(self, **settings):
        return solve_milp(
            self.problem, self.integer_columns, self.indicators, **settings
        )


def _parse(text, linear):
    source = np.frombuffer(text.encode("utf-8"), dtype=np.uint8)
    required = _abi.jkopt_read_model(source, float(linear), np.empty(0, dtype=np.uint8))
    output = np.empty(abs(required), dtype=np.uint8)
    if _abi.jkopt_read_model(source, float(linear), output) != required:
        raise RuntimeError("model size changed between parse calls")
    if required < 0:
        raise ValueError(output.tobytes().decode("utf-8"))
    record = json.loads(output.tobytes())
    name = record.pop("name")
    rows = record.pop("row_names")
    columns = record.pop("column_names")
    integers = record.pop("integer_columns")
    indicators = [
        Indicator(row, col, bool(trigger), float(lo), float(hi))
        for row, col, trigger, lo, hi in record.pop("indicators")
    ]
    if not record["q_row_ptr"]:
        for key in ("q_row_ptr", "q_col_idx", "q_values"):
            del record[key]
    return MpsModel(name, Problem(**record), rows, columns, integers, indicators)


def parse_mps(text):
    return _parse(text, True)


def parse_qps(text):
    return _parse(text, False)


class Saved:
    """Primal and dual batches for a particular layer and forward invocation."""

    def __init__(self, layer, x, y):
        self._layer = layer
        self._x = x
        self._y = y

    def primal(self):
        return self._x.copy()

    def dual(self):
        return self._y.copy()


class Layer:
    """Send flat batches to native Blood kernels with the shared CSR coefficients."""

    def __init__(self, row_ptr, col_idx, values, curvature, compliance, tolerance):
        d = _vector(curvature, finite=True)
        r = _vector(compliance, finite=True)
        a = _csr(row_ptr, col_idx, values, len(r), len(d))
        self._model = (*a, d, r)
        self._tolerance = float(tolerance)
        self._inverse = np.empty(len(r))
        self._run("prepare", self._inverse)
        self._inverse.flags.writeable = False
        self._warm = np.empty(0)
        self._lock = threading.Lock()
        self._iterations = 0

    def _run(self, operation, *buffers):
        fn = getattr(_abi, f"jkopt_layer_{operation}")
        code = fn(*self._model, self._tolerance, *buffers)
        if code == 1:
            raise ValueError("invalid batch dimensions for quadratic layer")
        if code == 2:
            raise ValueError("invalid coefficients, tolerance, or nonfinite input")
        if code == 3:
            raise ValueError("dependent hard equality rows")
        if code:
            raise RuntimeError(f"quadratic layer {operation} failed with status {code}")

    def reset(self):
        with self._lock:
            self._warm = np.empty(0)

    def forward(self, costs, targets):
        c = _vector(costs, finite=True)
        b = _vector(targets, finite=True)
        out = np.empty(c.size + b.size + 1)
        with self._lock:
            warm = self._warm if self._warm.size == b.size else np.empty(0)
            self._run("warm", self._inverse, warm, c, b, out)
            x, y = out[: c.size], out[c.size : -1]
            self._warm = y.copy()
            self._iterations = int(out[-1])
        # A tensor sharing this result may be mutated by the caller.
        return x.copy(), Saved(self, x, y)

    def adjoint(self, primal, dual):
        x = _vector(primal, finite=True)
        y = _vector(dual, finite=True)
        result = np.empty(x.size + y.size)
        self._run("adjoint", x, y, result)
        return result[: x.size], result[x.size :]

    def backward(self, saved, upstream):
        if not isinstance(saved, Saved) or saved._layer is not self:
            raise ValueError("saved solution belongs to a different layer")
        sizes = [len(v) for v in (saved._x, saved._y, *self._model[2:])]
        out = np.empty(sum(sizes))
        self._run(
            "backward",
            saved._x,
            saved._y,
            _vector(upstream, sizes[0], finite=True),
            out,
        )
        return np.split(out, np.cumsum(sizes[:-1]))


def _tangent_sizes(p):
    n, m = p.num_vars, p.num_rows
    return n, m, m, n, n, len(p.values), len(p.q_values)


@dataclass(frozen=True)
class ProblemTangent:
    objective: np.ndarray
    row_lower: np.ndarray
    row_upper: np.ndarray
    var_lower: np.ndarray
    var_upper: np.ndarray
    constraints: np.ndarray
    quadratic: np.ndarray | None = None

    @staticmethod
    def zeros(problem):
        return ProblemTangent(*(np.zeros(size) for size in _tangent_sizes(problem)))


@dataclass(frozen=True)
class SolutionTangent:
    x: np.ndarray
    y: np.ndarray
    objective: float

    @staticmethod
    def zeros(problem):
        return SolutionTangent(
            np.zeros(problem.num_vars), np.zeros(problem.num_rows), 0.0
        )


class Sensitivity:
    """Apply the original-unit derivative or its transpose using Blood's KKT solver."""

    def __init__(self, problem, solution):
        if problem.num_cones or solution.status != "optimal":
            raise ValueError("sensitivity requires an optimal LP or QP point")
        self._p = copy.copy(problem)
        self._x = _vector(solution.x, problem.num_vars, finite=True)
        self._y = _vector(solution.y, problem.num_rows, finite=True)
        self._apply(0, np.empty(0), 0)

    def _apply(self, mode, delta, size):
        config = np.array([mode, self._p.sense == "maximize"], dtype=np.uint64)
        out = np.empty(size)
        code = _abi.jkopt_sensitivity(config, *self._p.arrays(), self._x, self._y, delta, out)
        if code == 2:
            raise ValueError("invalid sensitivity data or dimension mismatch")
        if code:
            raise ValueError("nonunique derivative or failed numerical refinement")
        return out

    def jvp(self, change):
        n = self._p.num_vars
        sizes = _tangent_sizes(self._p)
        fields = (
            change.objective,
            change.row_lower,
            change.row_upper,
            change.var_lower,
            change.var_upper,
            change.constraints,
            change.quadratic,
        )
        delta = np.concatenate(
            [
                np.zeros(size) if v is None else _vector(v, size, finite=True)
                for v, size in zip(fields, sizes, strict=True)
            ]
        )
        result = self._apply(1, delta, n + self._p.num_rows + 1)
        return SolutionTangent(result[:n], result[n:-1], float(result[-1]))

    def vjp(self, upstream):
        sizes = _tangent_sizes(self._p)
        delta = np.concatenate(
            (
                _vector(upstream.x, self._p.num_vars, finite=True),
                _vector(upstream.y, self._p.num_rows, finite=True),
                [float(upstream.objective)],
            )
        )
        result = self._apply(2, delta, sum(sizes))
        return ProblemTangent(*np.split(result, np.cumsum(sizes[:-1])))
