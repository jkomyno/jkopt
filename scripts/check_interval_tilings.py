"""Plant schedules with a known minimum from the total demand over all periods."""

from random import Random
from typing import NamedTuple

from check_peak_loads import Job, mps

__all__ = ["SUITES", "generate", "mps", "optimum"]

SUITES = ("lines", "windows", "stagger", "trees", "gaps", "leaves")


class Tiling(NamedTuple):
    jobs: tuple[Job, ...]
    fixed: tuple[int, ...]
    starts: tuple[int, ...]


def _lines(rng, n, layers):
    tiles = []
    for _ in range(layers):
        weight = rng.randint(4, 20)
        start = 0
        for end in sorted(rng.sample(range(3, n - 3), rng.randint(2, 5))) + [n]:
            tiles.append((start, end, weight))
            start = end
    return tiles


def _tree(rng, n):
    tiles = [(0, n, rng.randint(31, 79))]
    for _ in range(rng.randint(13, 22)):
        areas = [(b - a) * w for a, b, w in tiles]
        pick = rng.choices(range(len(tiles)), weights=areas)[0]
        a, b, w = tiles.pop(pick)
        if w <= 3 or (b - a >= 4 and rng.randint(0, 1)):
            if b - a <= 2:
                tiles.append((a, b, w))
                continue
            mid = rng.randint(a + 1, b - 1)
            tiles.extend([(a, mid, w), (mid, b, w)])
        else:
            height = rng.randint(1, w - 1)
            tiles.extend([(a, b, height), (a, b, w - height)])
    return tiles


def generate(seed, suite):
    rng = Random(seed)
    n = rng.randint(76, 120)
    layers = rng.randint(3, 5)
    jobs = []
    if suite in ("lines", "windows", "stagger"):
        tiles = _lines(rng, n, layers)
    else:
        tiles = _tree(rng, n)
    fixed = [0] * n
    slack = n - 1
    for a, b, w in tiles:
        length = b - a
        if n == length or (suite == "leaves" and rng.randint(0, 5) == 0):
            for t in range(a, b):
                fixed[t] += w
            continue
        if suite in ("stagger", "gaps", "leaves"):
            # Remove less than one unit of average load in total.
            miss = rng.randint(0, min(slack // w, 2, length - 1))
            length -= miss
            slack -= miss * w
        starts = range(n - length + 1)
        if suite == "windows":
            starts = sorted({s for s in starts if rng.randint(0, 3) == 0} | {a})
        jobs.append((Job(w, tuple(range(s, s + length) for s in starts)), a))

    rng.shuffle(jobs)
    return Tiling(
        tuple(j for j, _ in jobs),
        tuple(fixed),
        tuple(a for _, a in jobs),
    )


def optimum(case):
    """Check a feasible plan against the ceiling of the least total area."""
    load = list(case.fixed)
    total = sum(load)
    n = len(load)
    for job, start in zip(case.jobs, case.starts, strict=True):
        total += job.load * min(map(len, job.intervals))
        active = next((span for span in job.intervals if span.start == start), None)
        if active is None:
            raise ValueError("the reference uses a missing placement")
        for t in active:
            load[t] += job.load

    lower = (total + n - 1) // n
    if max(load) != lower:
        raise ValueError("the reference misses the area bound")
    return lower
