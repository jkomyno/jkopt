"""Joint shooting with Python models and native Rust derivatives and solvers.

Pass relative positions to the distance methods on ``Terms``. For example,
``terms.capture("goal", [x[0] - 2, x[1]], 0.5)`` in ``terminal`` requires the
last position to be within 0.5 of (2, 0). Use ``terms.miss_distance`` for a
minimum distance at a sample.

In each interval of a chosen window, call
``terms.miss_distance_chord("clearance", start, end, radius, margin=1e-6)``.
Subtract the moving object's position at each corresponding endpoint. The
three conservative rows cover the straight chord between those offsets.
Offsets must be nonempty vectors of the same dimension. The radius is a
distance. The optional margin is in squared distance units. Invalid geometry
raises ``ValueError`` during the solve.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import _native
from .solver import Control

Dual = _native.Dual
Terms = _native.Terms


class Method(StrEnum):
    SQP = "sqp"
    SCP = "scp"


class Model:
    """Override dynamics. Stage and terminal costs and bounds are optional."""

    def dynamics(self, k: int, x: list[Dual], u: list[Dual]) -> Sequence[Dual | float]:
        """Return the entire next state for interval k."""
        raise NotImplementedError

    def stage(
        self, k: int, x: list[Dual], u: list[Dual], next_state: list[Dual], terms: Terms
    ) -> None:
        """Add running costs, losses and rows to the temporary accumulator."""

    def terminal(self, x: list[Dual], terms: Terms) -> None:
        """Add final costs, losses and rows."""


@dataclass(frozen=True)
class Violation:
    """Zero-based interval, row, constraint label and absolute violation."""

    stage: int
    row: int
    name: str
    amount: float


@dataclass(frozen=True)
class Report:
    """Solver diagnostics, also available after a stopped solve."""

    status: str
    iterations: int
    kkt_residual: float
    violation: float
    active_scenarios: tuple[int, ...]
    worst_row: Violation | None
    objective: float


def _report(result: _native.ReportData) -> Report:
    status, steps, kkt, violation, active, row, cost = result
    return Report(
        status,
        steps,
        kkt,
        violation,
        tuple(active),
        None if row is None else Violation(*row),
        cost,
    )


@dataclass(frozen=True)
class Solution:
    """Inspect status and replay violation before applying a control frame."""

    controls: NDArray[np.float64]
    states: NDArray[np.float64]
    report: Report
    _shifted: NDArray[np.float64]

    def shifted_controls(self) -> NDArray[np.float64]:
        """Return the shifted native seed, holding the final command."""
        return self._shifted.copy()


@dataclass(frozen=True)
class Trajectory:
    """One joint control box repeated at every stage. None selects single shooting."""

    model: Model
    initial: ArrayLike
    lower: ArrayLike
    upper: ArrayLike
    scenarios: int = 0
    segment: int | None = None

    def solve(
        self,
        seed: ArrayLike,
        method: Method | str = Method.SQP,
        *,
        device: str = "cpu",
        tolerance: float = 1e-6,
        step_tolerance: float = 1e-10,
        iteration_limit: int = 100,
        time_limit: float | None = None,
        control: Control | None = None,
    ) -> Solution:
        """Solve from flat time-major controls. Callback exceptions propagate."""

        def vector(x: ArrayLike) -> list[float]:
            a = np.asarray(x, dtype=float)
            if a.ndim != 1:
                raise ValueError("expected a flat vector")
            return a.tolist()

        u, x, shifted, report = _native.solve_trajectory(
            self.model,
            (vector(self.initial), vector(seed)),
            (vector(self.lower), vector(self.upper)),
            (self.scenarios, method, device, self.segment),
            (tolerance, step_tolerance, iteration_limit, time_limit),
            None if control is None else control._inner,
        )
        return Solution(
            np.asarray(u), np.asarray(x), _report(report), np.asarray(shifted)
        )
