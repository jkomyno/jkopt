# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5"]
# ///
"""Rebuild rectangle MILPs and check their reference costs in integer arithmetic.

Each job can use any cell. Place one point at each pair of interior cuts
dividing the two axes into nx+1 and ny+1 equal intervals. Every job must
contain a point in its interior, so concurrent jobs use distinct points.
Any feasible schedule therefore induces a partition into at most nx*ny
sequences. Conversely the common cells realize every such partition.

The reference table supplies a partition and integer job prices. Only
the MILP enters the solver. Prices help prune the separate exact check.
"""

import argparse
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

DATA = Path(__file__).resolve().parents[1] / "benchmarks/schedules.tsv"
UNIT = 100_000
PANELS = {
    "schedule-basic": {"short": 96, "small": 72, "wide": 96, "balanced": 48},
    "schedule-mixed": {"mixed": 48, "broad": 240, "long": 384},
    "schedule-perturbed": {"perturbed": 432},
    "schedule-varied": {"varied": 512},
    "schedule-ties": {"ties": 256},
}
GRIDS = {"serial": (1, 1), "pair": (1, 2), "strip": (3, 1), "square": (2, 2)}


class Job(NamedTuple):
    width: int
    height: int
    duration: int
    weight: int


class Case(NamedTuple):
    seed: int
    width: int
    height: int
    jobs: tuple[Job, ...]
    release: int
    gaps: tuple[int, ...]

    @property
    def base(self):
        return sum(
            job.weight * (self.release + job.duration - gap)
            for job, gap in zip(self.jobs, self.gaps, strict=True)
        )


def model(record):
    jobs = tuple(Job(*map(int, s.split(","))) for s in record["jobs"].split())
    width, height = int(record["width"]), int(record["height"])
    if not (3 <= len(jobs) <= 24 and 1 <= width <= 255 and 1 <= height <= 255) or any(
        not (1 <= j.width <= width and 1 <= j.height <= height
             and 1 <= j.duration <= 2048 and 1 <= j.weight <= 1_000_000) for j in jobs
    ):
        raise ValueError("invalid schedule dimensions")
    seed = int(record["seed"])
    rng = Random(seed + 9_931)
    gaps = tuple(rng.randrange(min(9, j.duration)) for j in jobs)
    return Case(seed, width, height, jobs, rng.randrange(6), gaps)


def references(panel=None, path=DATA):
    names = (
        (key, f"{group}-{i:04d}")
        for key, groups in PANELS.items()
        for group, count in groups.items()
        for i in range(count)
    )
    with path.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        for seed, ((key, name), record) in enumerate(zip(names, rows, strict=True), 67_402_017):
            if record["name"] != name or int(record["seed"]) != seed:
                raise ValueError(f"expected {name} with seed {seed}")
            if panel is None or key == panel:
                value = model(record).base + int(record["delay"])
                yield dict(record, manifest="schedules", status="opt", objective=str(value))


def instance(record):
    text = mps(model(record))
    if sha256(text.encode()).hexdigest() != record["sha256"]:
        raise ValueError(f"changed schedule input {record['name']}")
    return text


def generate(seed, suite):
    """Draw small instances including both endpoints of every common cell range."""
    nx, ny = GRIDS[suite]
    key = 4 * seed + nx * ny
    rng = Random(key)
    if rng.randrange(2):
        nx, ny = ny, nx
    width, height = rng.randint(32, 255), rng.randint(32, 255)
    count = rng.randint(5, 10)

    def sizes(room, cells):
        low, high = room // (cells + 1) + 1, room // cells
        values = [low, high] + [rng.randint(low, high) for _ in range(count - 2)]
        rng.shuffle(values)
        return values

    shape = zip(sizes(width, nx), sizes(height, ny), strict=True)
    jobs = []
    for w, h in shape:
        duration = rng.choice([1, 2048, rng.randint(2, 2047)])
        weight = rng.choice([1, 1_000_000, duration * 17, rng.randint(2, 999_999)])
        jobs.append(Job(w, h, duration, weight))
    gaps = tuple(rng.randrange(j.duration) for j in jobs)
    return Case(key, width, height, tuple(jobs), rng.randrange(80), gaps)


def optimum(case):
    """Enumerate all subsets and all possible last jobs without assuming a rate order."""
    nx = case.width // max(j.width for j in case.jobs)
    ny = case.height // max(j.height for j in case.jobs)
    assert all(
        (nx + 1) * j.width > case.width and (ny + 1) * j.height > case.height
        for j in case.jobs
    )
    n = 1 << len(case.jobs)
    times = [0] * n
    delay = [0] * n
    for mask in range(1, n):
        choices = [(mask ^ (1 << i), j) for i, j in enumerate(case.jobs) if mask & (1 << i)]
        previous, last = choices[0]
        times[mask] = times[previous] + last.duration
        delay[mask] = min(delay[m] + times[m] * j.weight for m, j in choices)

    @cache
    def best(mask, cells):
        if mask.bit_count() <= cells:
            return 0
        if cells == 1:
            return delay[mask]
        # Reserve one job for the first cell to remove equivalent permutations.
        others = mask & (mask - 1)
        subset = others
        value = delay[mask]
        while subset:
            value = min(value, delay[mask ^ subset] + best(subset, cells - 1))
            subset = (subset - 1) & others
        return value

    return case.base + best(n - 1, nx * ny)


def mps(case, order=None):
    """Emit pairwise disjunctions using independent coordinate origins."""
    rows, columns, bounds, lower = {}, {}, {}, {}
    rng = Random(case.seed)
    total = sum(j.duration for j in case.jobs)

    def row(coeffs, right):
        r = f"r{len(rows)}"
        sign = rng.choice((-1, 1))
        rows[r] = ("G" if sign == 1 else "L", sign * right)
        for j, a in coeffs.items():
            columns[j][r] = sign * a

    for i, job in enumerate(case.jobs):
        start, end = f"t{i}", f"f{i}"
        columns[start] = {}
        columns[end] = {"obj": job.weight}
        lower[start] = case.release
        row({start: -1, end: 1}, job.duration - case.gaps[i])
        for k, room, size in (("x", case.width, job.width), ("y", case.height, job.height)):
            name = f"{k}{i}"
            columns[name] = {}
            lo = rng.randint(-7, 9)
            lower[name] = lo
            upper = lo + room - size
            bounds[name] = (lo, upper) if case.seed % 3 == 0 else upper

    for a, b in combinations(range(len(case.jobs)), 2):
        group = {}
        for i, j in ((a, b), (b, a)):
            job = case.jobs[i]
            for u, v, lag, size in (
                (f"f{i}", f"t{j}", case.gaps[i], total),
                (f"x{i}", f"x{j}", job.width, case.width),
                (f"y{i}", f"y{j}", job.height, case.height),
            ):
                z = f"z{len(rows)}"
                columns[z] = {}
                bounds[z] = None
                group[z] = 1
                shift = 0 if u.startswith("f") else lower[v] - lower[u]
                gain = size + rng.randrange(8)
                row({u: -1, v: 1, z: -gain}, lag + shift - gain)
        row(group, 1)
        if rng.randrange(6) == 0:
            row(group, 1)
    text = binary_mps("occupancy", rows, columns, bounds, order)
    extra = "".join(
        f" LO bnd {j} {v}\n" for j, v in lower.items()
        if v and not isinstance(bounds.get(j), tuple)
    )
    return text.replace("ENDATA", extra + "ENDATA")


def verify(record):
    import numpy as np

    case = model(record)
    jobs = case.jobs
    n = len(jobs)
    nx = case.width // max(j.width for j in jobs)
    ny = case.height // max(j.height for j in jobs)
    q = nx * ny
    if not 1 <= q <= 4 or any(
        (nx + 1) * j.width <= case.width or (ny + 1) * j.height <= case.height
        for j in jobs
    ):
        raise ValueError("invalid common cells")

    # The cheapest order in a cell charges min(d_i*w_j, d_j*w_i)
    # for each pair, achieved by sorting on duration / weight.
    lanes = list(map(int, record["assignment"]))
    if len(lanes) != n or max(lanes) >= q:
        raise ValueError("invalid assignment")
    delay = sum(
        min(a.duration * b.weight, b.duration * a.weight)
        for (i, a), (j, b) in combinations(enumerate(jobs), 2)
        if lanes[i] == lanes[j]
    )
    if int(record["delay"]) != delay:
        raise ValueError("wrong assignment cost")

    ordered = sorted(jobs, key=lambda j: Fraction(j.duration, j.weight))
    price = list(map(int, record["prices"].split()))
    total = sum(j.duration for j in jobs)
    charge = UNIT * total * sum(j.weight for j in jobs)
    # Each entry combines distinct rebates and at most this much waiting.
    # This also bounds intermediate sums before the minimum is taken.
    if len(price) != n or charge + sum(map(abs, price)) >= 2**63:
        raise ValueError("invalid price range")

    # Give a rebate for each scheduled job. For every cell compute
    # the cheapest subset from each possible initial load. Arrays
    # beyond the sum of the earlier durations are unnecessary.
    time = np.arange(total + 1, dtype=np.int64)
    costs = [None] * n + [np.zeros(total + 1, dtype=np.int64)]
    for i in reversed(range(n)):
        d, w = ordered[i].duration, ordered[i].weight * UNIT
        total -= d
        later = costs[i + 1]
        costs[i] = np.minimum(later[:total + 1], later[d:] + time[:total + 1] * w - price[i])

    # The sum of rebates is fixed over any cover. Only look for a
    # strictly cheaper partition. Discard cells spending more than
    # the entire budget above q independent minima.
    least = int(costs[0][0])
    budget = (delay - 1) * UNIT - sum(price) - q * least
    if budget < 0:
        return 0
    cells = {}

    def visit(i, t, mask, paid):
        if paid + int(costs[i][t]) > budget:
            return
        if i == n:
            cells[mask] = paid
            return
        job = ordered[i]
        visit(i + 1, t, mask, paid)
        visit(i + 1, t + job.duration, mask | (1 << i),
              paid + t * job.weight * UNIT - price[i])

    visit(0, 0, 0, -least)
    options = sorted((v, m) for m, v in cells.items() if m)

    def cheaper(left, count, cap):
        if not left:
            return -count * least <= cap
        if count == 1:
            return cells.get(left, cap + 1) <= cap
        pivot = left & -left
        for cost, mask in options:
            if cost > cap:
                break
            if mask & pivot and not mask & ~left and cheaper(left ^ mask, count - 1, cap - cost):
                return True
        return False

    if cheaper((1 << n) - 1, q, budget):
        raise ValueError("cheaper partition exists")
    return len(cells)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=PANELS)
    args = parser.parse_args()
    count = searches = cells = 0
    for record in references(args.panel):
        instance(record)
        try:
            examined = verify(record)
        except ValueError as exc:
            raise ValueError(f"{record['name']}: {exc}") from exc
        cells += examined
        searches += examined > 0
        count += 1
    print(f"{count} checked, {searches} needed enumeration of {cells} candidate cells")


if __name__ == "__main__":
    main()
