"""Enumerate the peak usage of competing resources, including noncontiguous loads."""

from random import Random

import numpy as np

from check_peak_loads import Case, Job, mps

__all__ = ["SUITES", "generate", "mps", "optimum"]

SUITES = ("pairs", "bands", "rotations", "sets", "dense", "large")


def generate(seed, suite):
    rng = Random(seed)
    n = rng.randint(8, 64)
    fixed = tuple(rng.randint(0, 30) for _ in range(n))
    count, width = {
        "pairs": (16, 2),
        "bands": (10, 3),
        "rotations": (8, 4),
        "sets": (10, 3),
        "dense": (8, 4),
        "large": (16, 2),
    }[suite]
    jobs = []
    for _ in range(count):
        options = []
        duration = rng.randint(1, n // 2)
        for k in range(width):
            if suite in ("pairs", "large"):
                # Mutually exclusive machines, plus shared resources.
                active = [k, *rng.sample(range(2, n), rng.randint(0, n // 3))]
            elif suite == "bands":
                start = rng.randrange(n - duration + 1)
                active = range(start, min(n, start + duration + rng.randint(0, n // 4)))
            elif suite == "rotations":
                start = rng.randrange(n)
                active = [(start + t) % n for t in range(duration)]
            else:
                size = rng.randint(n // 2, n - 1) if suite == "dense" else rng.randint(1, n // 3)
                active = rng.sample(range(n), size)
            options.append(tuple(sorted(active)))
        load = rng.randint(1, 120) if suite != "large" else rng.randint(1000, 65535)
        jobs.append(Job(load, tuple(options)))
    return Case(tuple(jobs), fixed)


def _plans(jobs, n):
    # One row per plan for this half of the jobs, one column per resource.
    plans = np.zeros((1, n), dtype=np.int64)
    for job in jobs:
        choices = np.zeros((len(job.intervals), n), dtype=np.int64)
        for i, active in enumerate(job.intervals):
            choices[i, list(active)] = job.load
        plans = (plans[:, None, :] + choices).reshape(-1, n)
    return plans


def optimum(case):
    """Check all 59,049 or 65,536 plans with one matrix per resource."""
    mid = len(case.jobs) // 2
    n = len(case.fixed)
    left = _plans(case.jobs[:mid], n) + case.fixed
    right = _plans(case.jobs[mid:], n)
    peaks = np.zeros((len(left), len(right)), dtype=np.int64)
    work = np.empty_like(peaks)
    for a, b in zip(left.T, right.T, strict=True):
        np.add.outer(a, b, out=work)
        np.maximum(peaks, work, out=peaks)
    return int(peaks.min())
