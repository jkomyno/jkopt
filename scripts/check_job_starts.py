# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Single-machine job schedules with one or two ordering bits per pair."""

from random import Random
from typing import NamedTuple

from check_schedule import minimum
from mps_order import binary_mps

SUITES = ("paired", "shared", "hybrid")


class Jobs(NamedTuple):
    release: tuple[int, ...]
    due: tuple[int, ...]
    length: tuple[int, ...]
    style: str
    aggregate: bool


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown schedule {suite}")
    rng = Random(seed)
    n = 5 + seed % 7
    length = tuple(rng.randint(1, 13) for _ in range(n))
    release = tuple(rng.randint(0, sum(length) // 2) for _ in range(n))
    due = tuple(rng.randint(-6, sum(length)) for _ in range(n))
    return Jobs(release, due, length, suite, seed % 2 == 0)


def optimum(case):
    return minimum(case.release, case.due, case.length)


def mps(case, order=None):
    rows, cols, bounds = {}, {}, {}
    # Every earliest schedule finishes by this horizon. Thus the
    # deactivated inequality can never cut off the optimum.
    horizon = max(case.release) + sum(case.length)
    lower = []
    for i, duration in enumerate(case.length):
        start, late, due = f"start{i}", f"late{i}", f"due{i}"
        rows[due] = ("L", case.due[i])
        cols[start] = {due: 1}
        cols[late] = {due: -1}
        lower.append(f" LO bnd {start} {case.release[i]}")
        for k in (start, late):
            cols[k]["price" if case.aggregate else "obj"] = 1
        for j in range(i):
            pair = f"{i}_{j}"
            shared = case.style == "shared" or (
                case.style == "hybrid" and (i + j) % 2 == 1
            )
            a, b = f"before{pair}", f"after{pair}"
            x, y = f"x{pair}", f"y{pair}"
            cols[start].update({a: -1, b: 1})
            cols[f"start{j}"].update({a: 1, b: -1})
            big = horizon + (i + 2 * j) % 5
            rows[a] = ("G", duration)
            cols[x] = {a: big}
            bounds[x] = None
            if shared:
                cols[x][b] = -big
                rows[b] = ("G", case.length[j] - big)
            else:
                eq = f"pair{pair}"
                rows[eq] = ("E", 1)
                cols[x][eq] = 1
                rows[b] = ("G", case.length[j])
                cols[y] = {eq: 1, b: big + j}
                bounds[y] = None
    if case.aggregate:
        rows["price"] = ("L", 0)
        cols["total"] = {"obj": 1, "price": -1}
    text = binary_mps("schedule", rows, cols, bounds, order)
    return text.replace("ENDATA\n", "\n".join([*lower, "ENDATA", ""]))
