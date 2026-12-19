"""Shared enums, exceptions, and settings for the jkopt Python API."""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
import math


class JkoptError(Exception):
    """Base exception for jkopt Python API errors."""


class InvalidProblemError(JkoptError, ValueError):
    """Raised when a problem, model, or solver setting is invalid."""


class SolverError(JkoptError, RuntimeError):
    """Raised when the native solver encounters an internal failure."""


class NonDifferentiableError(JkoptError, ValueError):
    """Raised when an LP or QP solution has no unique derivative."""


class Sense(StrEnum):
    """Optimization direction."""

    MINIMIZE = "minimize"
    MAXIMIZE = "maximize"


class Status(StrEnum):
    """Termination status of a continuous solve."""

    OPTIMAL = "optimal"
    INFEASIBLE = "infeasible"
    UNBOUNDED = "unbounded"
    ITERATION_LIMIT = "iteration_limit"
    TIME_LIMIT = "time_limit"
    INTERRUPTED = "interrupted"
    NUMERICAL_ERROR = "numerical_error"
    DEVICE_ERROR = "device_error"


class MilpStatus(StrEnum):
    """Termination status of a mixed-integer solve."""

    OPTIMAL = "optimal"
    INFEASIBLE = "infeasible"
    NODE_LIMIT = "node_limit"
    ITERATION_LIMIT = "iteration_limit"
    TIME_LIMIT = "time_limit"
    INTERRUPTED = "interrupted"
    UNBOUNDED_RELAXATION = "unbounded_relaxation"
    NUMERICAL_ERROR = "numerical_error"


class BasisStatus(StrEnum):
    """Simplex basis position of a variable or row."""

    BASIC = "basic"
    LOWER = "lower"
    UPPER = "upper"
    FREE = "free"


class Precision(StrEnum):
    """Working precision for iterative solves."""

    F64 = "f64"
    F32 = "f32"


@dataclass(frozen=True)
class Settings:
    """Configuration for a continuous or mixed-integer solve.

    Attributes:
        device: ``"cpu"``, ``"wgpu"``, ``"cuda"``, ``"cpu:RxC"``, or ``"cuda:RxC"``.
        precision: ``"f64"`` or ``"f32"`` (residuals are always measured in f64).
        tolerance: Relative primal/dual/gap optimality tolerance.
        iteration_limit: Maximum iteration count.
        time_limit: Optional wall-clock limit in seconds.
        check_every: Iterations between convergence checks.
        threads: Number of CPU threads (requires ``threads`` feature above 1).
        control: Optional :class:`Control` handle for cancellation and progress.
    """

    device: str = "cpu"
    precision: Precision | str = Precision.F64
    tolerance: float = 1e-4
    iteration_limit: int = 2**64 - 1
    time_limit: float | None = None
    check_every: int = 64
    threads: int = 1
    control: object | None = None

    def to_kwargs(self) -> dict[str, object]:
        """Convert settings into keyword arguments accepted by the native layer."""
        if not math.isfinite(self.tolerance) or self.tolerance <= 0.0:
            raise InvalidProblemError("tolerance must be finite and positive")
        if self.time_limit is not None and (
            not math.isfinite(self.time_limit) or self.time_limit < 0.0
        ):
            raise InvalidProblemError("time_limit must be finite and nonnegative")
        return {
            "device": str(self.device),
            "precision": str(self.precision),
            "tolerance": float(self.tolerance),
            "iteration_limit": int(self.iteration_limit),
            "time_limit": None if self.time_limit is None else float(self.time_limit),
            "check_every": int(self.check_every),
            "threads": int(self.threads),
            "control": getattr(self.control, "_inner", self.control),
        }
