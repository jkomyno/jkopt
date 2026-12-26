"""Summarize paired integer_trials.py output folders on standard output."""

import csv
import statistics
import sys
from pathlib import Path


def select(row):
    family = row["name"].split("-")[0]
    if family in ("binary", "mixed"):
        return ["control"]
    if family in ("tiny", "pricetest"):
        return ["exhaustive"]
    if family == "gen":
        return ["gen"]
    return ["pure", "quarters" if family == "quarters" else "whole"]


def summarize(label, panel, cap, trials, build):
    runs = list(trials.values())
    repeats = len(runs[0][build])

    def values(field, repeat=0):
        return [
            float(r[build][repeat][field])
            for r in runs
            if r[build][repeat][field] != ""
        ]

    for r in runs:
        assert set(r) == {"before", "after"}
        for pair in r.values():
            assert [int(item["rep"]) for item in pair] == list(range(repeats))
        for field in (
            "status",
            "objective",
            "bound",
            "gap",
            "nodes",
            "root_bound",
            "strengthened_bound",
            "tree_lps",
            "iterations",
        ):
            assert len({point[field] for point in r[build]}) == 1, (
                label,
                cap,
                panel,
                field,
            )
    out = {
        "study": label,
        "panel": panel,
        "cap": cap,
        "build": build,
        "repeats": repeats,
        "models": len(runs),
    }
    for status in ("Optimal", "NodeLimit", "TimeLimit", "IterationLimit"):
        out[status] = sum(r[build][0]["status"] == status for r in runs)
    out["points"] = len(values("objective"))
    out["bounds"] = len(values("bound"))
    out["root_bounds"] = len(values("root_bound"))
    out["gaps"] = len(values("gap"))
    out["gap_sum"] = sum(values("gap"))
    out["max_violation"] = max(values("violation"), default=None)
    for field in ("nodes", "tree_lps", "iterations"):
        out[field] = int(sum(values(field)))
    for field in (
        "objective",
        "bound",
        "root_bound",
        "strengthened_bound",
        "nodes",
        "gap",
    ):
        sign = -1 if "bound" in field else 1
        moves = [
            sign * (float(r[build][0][field]) - float(r["before"][0][field]))
            for r in runs
            if r[build][0][field] and r["before"][0][field]
        ]
        out[field + "_better"] = sum(v < -1e-8 for v in moves)
        out[field + "_worse"] = sum(v > 1e-8 for v in moves)
    first = [
        statistics.median(times) if (times := values("first_incumbent_s", i)) else None
        for i in range(repeats)
    ]
    solve = [sum(values("time", i)) for i in range(repeats)]
    for column, series in [("first_ms", first), ("solve_ms", solve)]:
        for name, metric in [("min", min), ("median", statistics.median), ("max", max)]:
            out[column + "_" + name] = (
                None if None in series else round(metric(series) * 1000, 7)
            )
    return out


def report(path):
    groups = {}
    with (path / "trials.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            assert not row["error"], row
            for panel in select(row):
                trials = groups.setdefault((row["cap"], panel), {})
                pairs = trials.setdefault(row["name"], {})
                pairs.setdefault(row["build"], []).append(row)
    assert groups
    for (cap, panel), trials in groups.items():
        for build in ("before", "after"):
            yield summarize(path.name, panel, cap, trials, build)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) < 2:
        raise SystemExit("usage: python integer_summary.py OUTPUT_FOLDER ...")
    records = [row for folder in sys.argv[1:] for row in report(Path(folder))]
    writer = csv.DictWriter(
        sys.stdout, fieldnames=records[0], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(records)
