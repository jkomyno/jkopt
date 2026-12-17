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
        suite.startswith(("netlib", "generated"))
        and not float(row["objective_error"]) <= 1e-8
    ):
        return None
    return float(row["seconds"])


def dominates(a, b):
    """Minimize all recorded metrics, requiring at least one strict improvement."""
    return a != b and all(x <= y for x, y in zip(a, b, strict=True))


def compare(suite, local, rounds, resources=False, losses=False):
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
        if losses:
            for case in sorted(theirs):
                if case not in ours or dominates(theirs[case], ours[case]):
                    manifest, name = case
                    yield (
                        suite,
                        solver,
                        manifest or "",
                        name,
                        "slower" if case in ours else "unverified",
                        ours[case][0] if case in ours else "",
                        theirs[case][0],
                    )
            continue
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--resources",
        action="store_true",
        help="compare solve time, process wall time and peak RSS jointly on MILPs",
    )
    mode.add_argument(
        "--losses",
        action="store_true",
        help="list cases where a verified peer was faster or jkopt missed a check",
    )
    options = parser.parse_args()
    resources = options.resources
    if options.losses:
        print("suite", "peer", "manifest", "name", "reason", "jkopt_s", "peer_s", sep="\t")
    else:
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
        ("netlib-pricing", "auto", 2),
        ("netlib-advance", "auto", 2),
        ("netlib-transpose", "auto", 6),
        ("netlib-advance-peer", "auto", 4),
        ("netlib-advance-retest", "auto", 16),
        ("generated-advance-peer", "auto", 4),
        ("compact-advance", "jkopt", 1),
        ("assignment-gurobi", "jkopt", 2),
        ("netlib-gurobi", "auto", 4),
        ("generated-gurobi", "auto", 4),
        ("compact-gurobi", "jkopt", 1),
        ("compact-retest", "jkopt", 3),
        ("timing-gurobi", "jkopt", 1),
        ("allocations-gurobi", "jkopt", 1),
    ]:
        if resources and args[0] not in (
            "compact",
            "compact-update",
            "compact-advance",
            "paths",
            "allocations",
            "compact-gurobi",
            "compact-retest",
            "timing-gurobi",
            "allocations-gurobi",
        ):
            continue
        for result in compare(*args, resources=resources, losses=options.losses):
            print(*result, sep="\t")
