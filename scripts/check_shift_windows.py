# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Price overlapping shifts by enumerating the loads left in each time slot."""

from functools import lru_cache
from random import Random

from check_start_choices import Case, Job, mps
from compare_known_milp import panel_options, run_panel, seeded_panel

SUITES = ("balances", "direct", "peak", "direct-peak", "paired", "paired-peak")
LARGE = (
    "units",
    "direct-units",
    "noisy-peak",
    "direct-noisy",
    "noisy",
    "direct-units-peak",
)

IRREGULAR = (
    "random",
    "direct-random",
    "random-peak",
    "direct-random-peak",
    "similar",
    "direct-similar-peak",
)

SPANNING = ("spanning", "direct-spanning", "spanning-peak", "direct-spanning-peak")


def encoding(suite):
    if suite.startswith("direct-"):
        return "direct-peak" if suite.endswith("-peak") else "direct"
    return "peak" if suite.endswith("-peak") else "balances"


def spanning(seed, suite):
    """Place long jobs that may complete at the same time or a slot apart."""
    rng = Random(seed)
    capacity = rng.choice((3, 5, 11, 67, 521, 16381, 65536, 131072))
    first = rng.randint(1, capacity - 1)
    jobs = []
    # Two groups of jobs can run side by side. Different partitions
    # create long idle gaps, near ties and shared completion times.
    boundary = rng.choice((64, 128, 192)) + rng.randint(-1, 1)
    common = rng.choice((boundary, 128, 192))
    for load, split in ((first, boundary), (capacity - first, common)):
        points = {rng.randint(2, 6), split, 256}
        if rng.randrange(2):
            points.add(rng.randint(19, 53))
        ends = sorted(points)
        for t, end in zip(ends, ends[1:]):
            duration = end - t - rng.randint(0, 3)
            width = rng.randint(2, 5)
            # Keep t in the window and every completion at or before 256.
            release = max(1, min(256 - duration - (width - 1), t - rng.randrange(width)))
            starts = tuple(range(release, release + width))
            jobs.append(Job(duration, load, t + rng.randint(-6, 2), starts))
    rng.shuffle(jobs)
    return Case(tuple(jobs), capacity, encoding(suite))


def generate(seed, suite):
    if suite in SPANNING:
        return spanning(seed, suite)
    if suite in LARGE:
        case = generate(seed, encoding(suite))
        # Each resource unit represents a batch of items. Leave some
        # spare items and vary the individual batch sizes independently.
        rng = Random(197 * seed)
        unit = rng.choice((331, 487, 512, 923, 1024, 2017, 3037))
        spread = rng.randint(1, 7) if "noisy" in suite else 0
        capacity = case.limit * (unit + spread) + rng.randrange(unit // 4)
        jobs = tuple(
            job._replace(load=job.load * unit + rng.randint(-spread, spread))
            for job in case.jobs
        )
        return Case(jobs, capacity, case.suite)
    if suite not in SUITES + IRREGULAR:
        raise ValueError(f"unknown schedule {suite}")
    rng = Random(seed)
    similar = "similar" in suite
    capacity = rng.randint(257, 61440) if suite in IRREGULAR else rng.randint(3, 18)
    count = rng.randint(24, 48)
    room = [capacity] * 256
    jobs = []
    last = 1

    # Start with a feasible plan. Make a random interval around each
    # start and draw due dates separately, so a schedule can improve
    # by moving work in either direction.
    for i in range(count):
        if i % 2 and suite.startswith("paired"):
            # Equal resource footprints can still have different
            # start windows and different marginal delay costs.
            duration, load = jobs[-1].duration, jobs[-1].load
        else:
            duration = rng.randint(1, 5)
            if similar:
                load = rng.randint(capacity // 4 + 1, 2 * capacity // 5)
            else:
                load = rng.randint(1, capacity)
        t = max(1, last - rng.randrange(5))
        while min(room[t : t + duration]) < load:
            t += 1
        for k in range(t, t + duration):
            room[k] -= load
        last = max(last, t)
        width = rng.randint(3, 5 if similar else 8)
        release = max(1, t - rng.randrange(width))
        due = release + rng.randint(-3, width - 2)
        jobs.append(Job(duration, load, due, tuple(range(release, release + width))))
    rng.shuffle(jobs)
    if suite in IRREGULAR:
        suite = encoding(suite)
    elif suite.startswith("paired"):
        suite = "balances" if suite == "paired" else "direct-peak"
    return Case(tuple(jobs), capacity, suite)


def optimum(case):
    """Match every job with every start. Retain the cheapest partial
    schedule for each vector of loads that future jobs can still see.
    """
    jobs = tuple(sorted(case.jobs, key=lambda job: min(job.starts)))
    return _cost(jobs, case.limit, case.peak)


# Recounts replay the same schedules under several exact rewrites.
# Keep only recent inputs and their optimum, never the load profiles.
@lru_cache(maxsize=128)
def _cost(jobs, capacity, peak):
    # Use the actual resource amounts, even when loads share an
    # apparent common unit. Keep the byte representation for small jobs.
    pack = bytes if capacity <= 255 else tuple
    states = {pack(): 0}
    for i, job in enumerate(jobs):
        first = min(job.starts)
        end = max(job.starts) + job.duration - first
        shift = min(jobs[i + 1].starts) - first if i + 1 < len(jobs) else 0
        new = {}
        for profile, value in states.items():
            loads = profile + pack([0] * (end - len(profile)))
            for t in job.starts:
                a = t - first
                b = a + job.duration
                span = loads[a:b]
                if max(span) + job.load > capacity:
                    continue
                delay = max(0, t - job.due)
                cost = max(value, delay) if peak else value + delay
                filled = pack(v + job.load for v in span)
                # Zero padding depends only on the windows already seen.
                tail = (loads[:a] + filled + loads[b:])[shift:]
                if tail not in new or cost < new[tail]:
                    new[tail] = cost
        if not new:
            raise ValueError("no feasible start choices")
        states = new
    return min(states.values())


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES + LARGE + IRREGULAR + SPANNING, 469361)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {"jobs": len(case.jobs)},
    )
