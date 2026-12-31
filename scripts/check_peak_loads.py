# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check peak loads over a discrete choice of intervals for each job."""

from collections.abc import Sequence
from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


SUITES = ("flat", "fixed", "wide")


class Job(NamedTuple):
    load: int
    intervals: tuple[Sequence[int], ...]


class Case(NamedTuple):
    jobs: tuple[Job, ...]
    fixed: tuple[int, ...]


def generate(seed, suite):
    rng = Random(seed)
    n = rng.randint(65, 90)
    jobs = []
    # Nine ternary choices exceed the interval search's 16,384 trials.
    count = 9 if suite == "wide" else 5 + seed % 3
    for _ in range(count):
        length = rng.randint(10, n // 2)
        starts = sorted(rng.sample(range(n - length), 3))
        spans = tuple(range(s, s + length + rng.randint(-3, 1)) for s in starts)
        jobs.append(Job(rng.randint(2, 31), spans))
    fixed = (0,) * n if suite == "flat" else tuple(rng.randint(0, 12) for _ in range(n))
    return Case(tuple(jobs), fixed)


def optimum(case):
    best = None
    for intervals in product(*(job.intervals for job in case.jobs)):
        load = list(case.fixed)
        for job, active in zip(case.jobs, intervals):
            for t in active:
                load[t] += job.load
        peak = max(load)
        if best is None or peak < best:
            best = peak
    return best


def mps(case, order=None):
    rows = {f"load{t}": ("L", -v) for t, v in enumerate(case.fixed)}
    cols = {"peak": {"obj": 1, **{row: -1 for row in rows}}}
    bounds = {}
    for i, job in enumerate(case.jobs):
        pick = f"pick{i}"
        rows[pick] = ("E", 1)
        for j, active in enumerate(job.intervals):
            key = f"x{i}_{j}"
            cols[key] = {pick: 1, **{f"load{t}": job.load for t in active}}
            bounds[key] = None
    return binary_mps("loads", rows, cols, bounds, order)


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 941650)
    run_panel(opts, panel, mps, lambda case: {"jobs": len(case.jobs)})
