"""Compare coverage and paired median times in the checked benchmark archives."""

import csv
from collections import defaultdict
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


def compare(suite, local, rounds):
    samples = defaultdict(lambda: defaultdict(dict))
    with (RESULTS / f"{suite}.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            key = row.get("manifest"), row["name"]
            trial = int(row.get("round", row.get("trial", "1")))
            group = samples[row["solver"]][key]
            if trial in group:
                raise ValueError(f"duplicate trial for {suite} {key}")
            group[trial] = checked_time(suite, row)

    times = {}
    for solver, cases in samples.items():
        times[solver] = {}
        for case, values in cases.items():
            if set(values) != set(range(1, rounds + 1)):
                raise ValueError(f"incomplete trials for {suite} {solver} {case}")
            if None not in values.values():
                times[solver][case] = median(values.values())

    ours = times.pop(local)
    for solver, theirs in times.items():
        cases = samples[solver].keys()
        if not cases <= samples[local].keys():
            raise ValueError(f"missing local cases for {solver}")
        both = ours.keys() & theirs.keys()
        faster = sum(ours[k] < theirs[k] for k in both)
        slower = sum(ours[k] > theirs[k] for k in both)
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
    print(
        "suite",
        "peer",
        "models",
        "jkopt",
        "peer_checked",
        "both",
        "faster",
        "slower",
        "tied",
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
    ]:
        for result in compare(*args):
            print(*result, sep="\t")
