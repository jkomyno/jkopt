# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate every interleaving of two mandatory job sequences."""

from itertools import combinations
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("integer", "quarter", "adjacent", "independent")


class Job(NamedTuple):
    release: int
    local: int
    other: tuple[int, ...]
    price: int


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown unit {suite}")
    rng = Random(seed)
    unit = 4 if suite == "integer" else 1

    lengths = [rng.randint(2, 6), rng.randint(2, 6)]

    def job(side):
        count = lengths[1 - side]
        if suite == "independent":
            cross = tuple(rng.randint(1, 28) for _ in range(count))
        elif suite == "adjacent":
            cross = tuple(sorted(rng.randint(1, 28) for _ in range(count)))
        else:
            cross = (unit * rng.randint(1, 28 // unit),) * count
        return Job(
            unit * rng.randrange(81 // unit),
            unit * rng.randint(1, 16 // unit),
            cross,
            rng.randint(1, 6),
        )

    return tuple(tuple(job(s) for _ in range(n)) for s, n in enumerate(lengths))


def optimum(case):
    # For any fixed sequence, delaying any start can only increase
    # later release times. Include every earlier job in the other
    # sequence, even if its separation is usually redundant.
    a, b = case
    n = len(a) + len(b)
    best = None
    for positions in combinations(range(n), len(a)):
        queue = [iter(a), iter(b)]
        starts = [[], []]
        total = 0
        for t in range(n):
            side = int(t not in positions)
            job = next(queue[side])
            start = job.release
            if starts[side]:
                start = max(start, starts[side][-1] + job.local)
            for i, prev in enumerate(starts[1 - side]):
                start = max(start, prev + job.other[i])
            starts[side].append(start)
            total += job.price * start
        if best is None or total < best:
            best = total
    return best / 4


def mps(case, order=None):
    rows, cols, bounds = {}, {}, {}
    jobs = case[0] + case[1]
    # Even a schedule with every delay in series fits this horizon.
    end = max(j.release for j in jobs) + sum(max(j.local, *j.other) for j in jobs)
    end += max(max(j.other) for j in jobs)
    for s, chain in enumerate(case):
        for i, job in enumerate(chain):
            name = f"t{s}_{i}"
            release = f"release{s}_{i}"
            rows[release] = ("G", job.release / 4)
            cols[name] = {"obj": job.price, release: 1}
            if i:
                lag = f"lag{s}_{i}"
                rows[lag] = ("G", job.local / 4)
                cols[name][lag] = 1
                cols[f"t{s}_{i - 1}"][lag] = -1
    for i, a in enumerate(case[0]):
        for j, b in enumerate(case[1]):
            left, right, bit = f"left{i}_{j}", f"right{i}_{j}", f"bit{i}_{j}"
            rows[left] = ("G", (b.other[i] - end) / 4)
            rows[right] = ("G", a.other[j] / 4)
            cols[f"t0_{i}"].update({left: -1, right: 1})
            cols[f"t1_{j}"].update({left: 1, right: -1})
            cols[bit] = {left: -end / 4, right: end / 4}
            bounds[bit] = None
    return binary_mps("merge", rows, cols, bounds, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 973639)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {"jobs": sum(map(len, case))},
    )
