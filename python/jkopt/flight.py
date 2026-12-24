"""Feedback planning for simulated planar agents, using the native trajectory solver."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal, NamedTuple

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import _native
from .solver import Control
from .trajectory import Report, Violation, _report
from .types import InvalidProblemError, SolverError

__all__ = [
    "Controller",
    "Disc",
    "Input",
    "Link",
    "Model",
    "Plan",
    "Report",
    "Scenario",
    "State",
    "Step",
    "Violation",
]


class State(NamedTuple):
    """Planar state in metres, seconds and radians."""

    x: float = 0.0
    y: float = 0.0
    speed: float = 0.0
    heading: float = 0.0

    @property
    def position(self) -> tuple[float, float]:
        return self.x, self.y


class Input(NamedTuple):
    thrust: float = 0.0
    turn_rate: float = 0.0


class Link(NamedTuple):
    first: int
    second: int
    range: float

    @property
    def agents(self) -> tuple[int, int]:
        return self.first, self.second


class Disc(NamedTuple):
    x: float
    y: float
    radius: float

    @property
    def center(self) -> tuple[float, float]:
        return self.x, self.y


@dataclass(frozen=True)
class Scenario:
    """One forecast indexed by interval, role and coordinate."""

    positions: ArrayLike


@dataclass(frozen=True)
class Step:
    inputs: NDArray[np.float64]
    states: NDArray[np.float64]


class Model(NamedTuple):
    """Native planar dynamics and limits. Parameters match Controller."""

    dt: float = 1.0
    drag: float = 0.0
    max_thrust: float = 2.0
    max_turn: float = 1.0
    max_speed: float = 10.0
    separation: float = 1.0
    effort: float = 0.1

    def advance(self, state: Sequence[float], command: Sequence[float]) -> State:
        """Advance one sample without clipping."""
        return State(*_native.flight_transition(self, state, command, False))

    def estimate(self, previous: Sequence[float], position: Sequence[float]) -> State:
        """Infer velocity and heading from one new position measurement."""
        return State(*_native.flight_transition(self, previous, position, True))


@dataclass(frozen=True)
class Plan:
    """One local solution in agent order. Apply only inputs[0] before replanning."""

    roles: NDArray[np.int64]
    inputs: NDArray[np.float64]  # (horizon, agents, 2)
    states: NDArray[np.float64]  # (horizon, agents, 4), after each command
    worst_scenario: int
    cost: float
    warm_started: bool
    iterations: int

    @property
    def steps(self) -> tuple[Step, ...]:
        return tuple(Step(u, x) for u, x in zip(self.inputs, self.states, strict=True))


class Controller:
    """Maintain one controller per ordered fleet. Links are (i, j, range) triples.

    By default the solver uses single shooting. Set segment to a positive
    interval count for multiple shooting. Both methods default to CPU. SCP can select a double-precision QP device.
    """

    def __init__(
        self,
        *,
        dt: float = 1.0,
        drag: float = 0.0,
        max_thrust: float = 2.0,
        max_turn: float = 1.0,
        max_speed: float = 10.0,
        separation: float = 1.0,
        effort: float = 0.1,
        links: Sequence[tuple[int, int, float]] = (),
        method: Literal["sqp", "scp"] = "sqp",
        segment: int | None = None,
        device: str = "cpu",
    ) -> None:
        try:
            self._inner = _native.FlightController(
                [dt, drag, max_thrust, max_turn, max_speed, separation, effort],
                list(links),
                method,
                device,
                segment,
            )
        except (ValueError, TypeError, OverflowError) as exc:
            raise InvalidProblemError(str(exc)) from exc

    def reset(self) -> None:
        """Clear cached commands and diagnostics after a change of agent identities."""
        self._inner.reset()

    def warm_start(self) -> NDArray[np.float64] | None:
        """Copy the shifted, flat time-major seed of thrust and turn pairs."""
        seed = self._inner.warm_start()
        return None if seed is None else np.asarray(seed)

    def last_report(self) -> Report | None:
        """Return diagnostics if the latest update reached a solver result."""
        result = self._inner.last_report()
        if result is None:
            return None
        return _report(result)

    def step(
        self,
        states: ArrayLike,
        scenarios: ArrayLike | Sequence[Scenario],
        discs: ArrayLike = (),
        *,
        tolerance: float = 1e-6,
        step_tolerance: float = 1e-10,
        iteration_limit: int = 100,
        time_limit: float | None = None,
        control: Control | None = None,
    ) -> Plan:
        """Plan from (agents, 4) observations and (scenarios, horizon, roles, 2) forecasts.

        State columns are x, y, speed, heading. Each forecast starts one interval
        ahead. Discs are (x, y, radius) rows. The cooperative time limit is in
        seconds for native planning. Input conversion is outside the budget.

        InvalidProblemError and SolverError discard the seed. On success only
        commands carry forward, shifted one step with the last frame repeated.
        Agent count and horizon must match to reuse them. Roles are reassigned.
        """
        try:
            if control is not None and not isinstance(control, Control):
                raise TypeError("expected a jkopt.Control handle")
            if (
                isinstance(scenarios, Sequence)
                and len(scenarios)
                and isinstance(scenarios[0], Scenario)
            ):
                if not all(isinstance(s, Scenario) for s in scenarios):
                    raise TypeError("inconsistent forecast types")
                scenarios = [s.positions for s in scenarios]
            roles, inputs, predicted, worst, cost, warm, steps = self._inner.step(
                np.asarray(states, dtype=float).tolist(),
                np.asarray(scenarios, dtype=float).tolist(),
                np.asarray(discs, dtype=float).tolist(),
                (tolerance, step_tolerance, iteration_limit, time_limit),
                None if control is None else control._inner,
            )
        except (ValueError, TypeError, OverflowError) as exc:
            self.reset()
            raise InvalidProblemError(str(exc)) from exc
        except RuntimeError as exc:
            raise SolverError(str(exc)) from exc
        return Plan(
            np.asarray(roles, dtype=np.int64),
            np.asarray(inputs),
            np.asarray(predicted),
            worst,
            cost,
            warm,
            steps,
        )
