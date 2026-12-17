"""Compare coverage and paired median times in the checked benchmark archives."""

import argparse
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import median

RESULTS = Path(__file__).resolve().parents[1] / "benchmarks/results/pareto"


def checked_time(suite, row):
    if "accepted" in row:
        return float(row["solve_s"]) if row["accepted"] == "1" else None
    if row["verified"] != "True":
        return None
    if (
        suite in ("netlib", "netlib-pairs", "generated")
        and not float(row["objective_error"]) <= 1e-8
    ):
        return None
    return float(row["seconds"])


def dominates(a, b):
    """Minimize all recorded metrics, requiring at least one strict improvement."""
    return a != b and all(x <= y for x, y in zip(a, b, strict=True))


def compare(suite, local, rounds, resources=False):
    samples = defaultdict(lambda: defaultdict(dict))
    with (RESULTS / f"{suite}.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            key = row.get("manifest"), row["name"]
            trial = int(row.get("round", row.get("trial", "1")))
            group = samples[row["solver"]][key]
            if trial in group:
                raise ValueError(f"duplicate trial for {suite} {key}")
            elapsed = checked_time(suite, row)
            if resources and elapsed is not None:
                values = (elapsed, float(row["wall_s"]), float(row["peak_mib"]))
                if not all(isfinite(x) and x >= 0 for x in values):
                    raise ValueError(f"invalid resource measurement for {suite} {key}")
                group[trial] = values
            else:
                group[trial] = elapsed

    times = {}
    for solver, cases in samples.items():
        times[solver] = {}
        for case, values in cases.items():
            if set(values) != set(range(1, rounds + 1)):
                raise ValueError(f"incomplete trials for {suite} {solver} {case}")
            if None not in values.values():
                if resources:
                    times[solver][case] = tuple(
                        map(median, zip(*values.values(), strict=True))
                    )
                else:
                    times[solver][case] = (median(values.values()),)

    ours = times.pop(local)
    for solver, theirs in times.items():
        cases = samples[solver].keys()
        if not cases <= samples[local].keys():
            raise ValueError(f"missing local cases for {solver}")
        both = ours.keys() & theirs.keys()
        faster = sum(dominates(ours[k], theirs[k]) for k in both)
        slower = sum(dominates(theirs[k], ours[k]) for k in both)
        yield (
            suite,
            solver,
            len(cases),
            len(ours.keys() & cases),
            len(theirs),
            len(both),
            faster,
            slower,
            len(both) - faster - slower,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--resources",
        action="store_true",
        help="compare solve time, process wall time and peak RSS jointly on MILPs",
    )
    resources = parser.parse_args().resources
    print(
        "suite",
        "peer",
        "models",
        "jkopt",
        "peer_checked",
        "both",
        "dominates" if resources else "faster",
        "dominated" if resources else "slower",
        "incomparable_or_tied" if resources else "tied",
        sep="\t",
    )
    for args in [
        ("netlib-pairs", "final", 3),
        ("netlib", "auto", 2),
        ("generated", "auto", 2),
        ("compact", "jkopt", 1),
        ("paths", "jkopt", 3),
        ("maros", "jkopt", 1),
        ("cblib", "jkopt", 1),
        ("compact-update", "jkopt", 1),
        ("allocations", "jkopt", 3),
        ("maros-load", "jkopt", 2),
        ("maros-update", "jkopt", 2),
        ("maros-five", "jkopt", 2),
        ("maros-retest", "jkopt", 5),
        ("cblib-update", "after", 1),
    ]:
        if resources and args[0] not in (
            "compact",
            "compact-update",
            "paths",
            "allocations",
        ):
            continue
        for result in compare(*args, resources=resources):
            print(*result, sep="\t")
