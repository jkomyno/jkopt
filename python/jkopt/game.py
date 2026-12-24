"""Simultaneous team tag and escape games on discrete boards."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum

import numpy as np
from numpy.typing import NDArray

from . import _native
from .solver import Control
from .types import InvalidProblemError, SolverError

Policy = _native.Policy
Team = Sequence[Sequence[Sequence[int]]]


class Scoring(StrEnum):
    """Count each exposed runner once per turn or once per play."""

    REPEATED = "repeated"
    DISTINCT = "distinct"


@dataclass(frozen=True)
class Outcome:
    """Points conceded and first safe turn in runner order."""

    damage: list[int]
    escaped_at: list[int | None]


@dataclass(frozen=True)
class Solution:
    """Mixed strategies, payoff matrix and checked pure-response bounds."""

    taggers: Policy
    runners: Policy
    payoff: NDArray[np.float64]
    lower: float
    upper: float


def routes(
    edges: Sequence[Sequence[int]],
    start: int,
    safe: Sequence[int],
    turns: int,
    limit: int = 1024,
) -> list[list[int]]:
    """Enumerate directed walks, staying at safety. Empty safe allows any endpoint."""
    try:
        return _native.game_routes(list(edges), start, list(safe), turns, limit)
    except (ValueError, TypeError, OverflowError) as exc:
        raise InvalidProblemError(str(exc)) from exc


class Game:
    """Menus have axes member, route, turn, including a common start per member.

    The team sizes and menu lengths may differ. All routes have equal duration.
    If safe is nonempty each runner must reach a safe square and remain there.
    """

    def __init__(
        self,
        taggers: Team,
        runners: Team,
        safe: Sequence[int] = (),
        scoring: Scoring | str = Scoring.REPEATED,
    ):
        try:
            self._game = _native.BoardGame(taggers, runners, list(safe), scoring)
        except (ValueError, TypeError, OverflowError) as exc:
            raise InvalidProblemError(str(exc)) from exc

    @property
    def taggers(self) -> list[list[list[int]]]:
        """Copy the taggers' route menus."""
        return self._game.taggers

    @property
    def runners(self) -> list[list[list[int]]]:
        """Copy the runners' route menus."""
        return self._game.runners

    @property
    def safe(self) -> list[int]:
        return self._game.safe

    @property
    def scoring(self) -> Scoring:
        return Scoring(self._game.scoring)

    def score(self, taggers: Sequence[int], runners: Sequence[int]) -> Outcome:
        """Replay a pair of route-index vectors without solving the LP."""
        try:
            return Outcome(*self._game.score(list(taggers), list(runners)))
        except (ValueError, TypeError, OverflowError) as exc:
            raise InvalidProblemError(str(exc)) from exc

    def solve(
        self,
        *,
        tolerance: float = 1e-8,
        iteration_limit: int = 2**64 - 1,
        time_limit: float | None = None,
        control: Control | None = None,
    ) -> Solution:
        """Compute both joint distributions. Each team samples independently."""
        try:
            a, b, matrix, lo, hi = self._game.solve(
                tolerance,
                iteration_limit,
                time_limit,
                None if control is None else control._inner,
            )
        except (ValueError, TypeError, OverflowError) as exc:
            raise InvalidProblemError(str(exc)) from exc
        except RuntimeError as exc:
            raise SolverError(str(exc)) from exc
        return Solution(a, b, np.asarray(matrix), lo, hi)
