# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate start choices under shared capacity and individual or peak delays."""

from functools import cache
from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Job(NamedTuple):
    duration: int
    load: int
    due: int
    starts: tuple[int, ...]


class Case(NamedTuple):
    jobs: tuple[Job, ...]
    limit: int
    suite: str

    @property
    def peak(self):
        return self.suite in ("peak", "direct-peak")

    @property
    def direct(self):
        return self.suite in ("direct", "direct-peak")


def generate(seed, suite):
    count = {"shifts": 4, "long": 16}.get(suite)
    if count:
        # Independently schedulable shifts share the same capacity.
        # Move the deadlines with their starts to preserve delay costs.
        jobs = []
        offset = 0
        for k in range(count * seed, count * (seed + 1)):
            shift = generate(k, "balances")
            for job in shift.jobs:
                starts = tuple(t + offset for t in job.starts)
                jobs.append(job._replace(due=job.due + offset, starts=starts))
            offset += sum(job.duration for job in shift.jobs)
        Random(seed).shuffle(jobs)
        return Case(tuple(jobs), shift.limit, suite)

    rng = Random(seed)
    if suite in ("windows", "direct-windows", "peak-windows", "direct-peak-windows"):
        # Construct one feasible plan, then add all nearby alternatives.
        # Vary due dates independently of the earliest available starts.
        capacity = rng.randint(2, 7)
        room = [capacity] * 64
        jobs = []
        for _ in range(7):
            duration = rng.randint(1, 5)
            load = rng.randint(1, capacity)
            t = rng.randint(1, 5)
            while min(room[t : t + duration]) < load:
                t += 1
            for k in range(t, t + duration):
                room[k] -= load
            first = max(1, t - rng.randrange(5))
            starts = tuple(range(first, first + 5))
            jobs.append(Job(duration, load, rng.randint(-2, t + 1), starts))
        rng.shuffle(jobs)
        encoding = suite.removesuffix("-windows") if suite != "windows" else "balances"
        return Case(tuple(jobs), capacity, encoding)

    if suite == "machine":
        lengths = [rng.randint(3, 5) for _ in range(11 + seed % 3)]
        horizon = sum(lengths)
        jobs = tuple(
            Job(length, 1, rng.randint(1, horizon // 2), tuple(range(1, horizon - length + 2)))
            for length in lengths
        )
        return Case(jobs, 1, suite)

    lengths = [rng.randint(1, 3) for _ in range(5 + seed % 3)]
    horizon = sum(lengths)
    jobs = []
    first = 1
    for length in lengths:
        # Retain a feasible sequential plan among competing earlier starts.
        slots = set(range(1, horizon - length + 2))
        slots.remove(first)
        starts = sorted([first, *rng.sample(sorted(slots), 3)])
        jobs.append(Job(length, rng.randint(1, 3), rng.randint(1, horizon // 2), tuple(starts)))
        first += length
    rng.shuffle(jobs)
    return Case(tuple(jobs), 3, suite)


def optimum(case):
    if case.suite == "machine":
        # Each job can use every start that fits. The durations fill
        # the horizon, so every feasible plan is a permutation.
        @cache
        def remaining(mask, first):
            if not mask:
                return 0
            return min(
                max(0, first - job.due) + remaining(mask ^ (1 << k), first + job.duration)
                for k, job in enumerate(case.jobs)
                if mask & (1 << k)
            )

        return remaining((1 << len(case.jobs)) - 1, 1)

    # No load crosses a gap between disjoint job windows. This also
    # works when a shift itself splits into smaller independent pieces.
    jobs = sorted(case.jobs, key=lambda job: min(job.starts))
    end = None
    for i, job in enumerate(jobs):
        if end is not None and min(job.starts) >= end:
            left = optimum(case._replace(jobs=tuple(jobs[:i])))
            right = optimum(case._replace(jobs=tuple(jobs[i:])))
            return max(left, right) if case.peak else left + right
        finish = max(job.starts) + job.duration
        end = finish if end is None else max(end, finish)

    best = None
    for starts in product(*(job.starts for job in jobs)):
        delays = [max(0, t - j.due) for t, j in zip(starts, jobs)]
        cost = max(delays) if case.peak else sum(delays)
        if best is not None and cost >= best:
            continue
        if all(
            sum(j.load for t, j in zip(starts, jobs) if t <= k < t + j.duration) <= case.limit
            for k in starts
        ):
            best = cost
    if best is None:
        raise ValueError("no feasible start choices")
    return best


def mps(case, order=None):
    rows, cols, bounds = {}, {}, {}
    horizon = max(max(j.starts) + j.duration - 1 for j in case.jobs)
    for k in range(1, horizon + 1):
        row = f"load{k}"
        rows[row] = ("E", 0)
        cols[f"z{k}"] = {row: 1}
        bounds[f"z{k}"] = case.limit
        if k > 1 and not case.direct:
            cols[f"z{k-1}"][row] = -1

    for i, job in enumerate(case.jobs):
        pick, start, charge = f"pick{i}", f"start{i}", f"delay{i}"
        rows[pick] = ("E", 1)
        rows[start] = ("E", 0)
        rows[charge] = ("G", -job.due)
        cols[f"s{i}"] = {start: 1, charge: -1}
        bounds[f"s{i}"] = horizon
        delay = "peak" if case.peak else f"d{i}"
        cols.setdefault(delay, {"obj": 1})[charge] = 1
        for t in job.starts:
            key = f"x{i}_{t}"
            entries = {pick: 1, start: -t}
            if case.direct:
                for k in range(t, t + job.duration):
                    entries[f"load{k}"] = -job.load
            else:
                entries[f"load{t}"] = -job.load
                if t + job.duration <= horizon:
                    entries[f"load{t+job.duration}"] = job.load
            cols[key] = entries
            bounds[key] = None
    return binary_mps("starts", rows, cols, bounds, order)


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    suites = (
        "balances", "direct", "peak", "shifts", "long", "machine",
        "windows", "direct-windows", "peak-windows", "direct-peak-windows",
    )
    opts = panel_options(__doc__, suites, 527031)
    run_panel(opts, panel, mps, lambda case: {"jobs": len(case.jobs)})
