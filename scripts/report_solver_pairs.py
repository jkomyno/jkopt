"""Recount strict passes on the five original-order pairs per model."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from report_miplib_progress import BENCH, WORKERS, groups, manifest, mip

ROUNDS = 5


def flag_value(row, field):
    if row[field] not in ("True", "False", "1", "0"):
        raise ValueError(f"missing or invalid {field} for {row['name']} round {row['round']}")
    return row[field] in ("True", "1")


def check_cone_score(row, *, mixed):
    """Cross-check recorded decisions against the errors and the actual solve time."""
    tolerance = float(row["tolerance"])
    on_time = 0 <= float(row["seconds"]) <= float(row["limit"])

    def within(*keys):
        return all(row[k] and 0 <= float(row[k]) <= tolerance for k in keys)

    if mixed:
        feasible = within("linear", "cone", "integrality")
        passed = feasible and on_time and row["status"] == "Optimal" and within(
            "gap", "objective_error", "reference_error"
        )
        checks = {"feasible": feasible, "accepted": passed}
    else:
        claimed = flag_value(row, "claimed")
        if claimed and row["status"] != "Optimal":
            raise ValueError(f"inconsistent claimed status for {row['name']} round {row['round']}")
        kkt = claimed and on_time and within("primal", "cone", "dual", "gap")
        passed = kkt and (not row["bound_error"] or within("bound_error"))
        checks = {"kkt_pass": kkt, "verified": passed}
    for field, decision in checks.items():
        if flag_value(row, field) != decision:
            raise ValueError(f"inconsistent {field} for {row['name']} round {row['round']}")


def pairs(rows, names, workers, worker, flag):
    """Keep failures in the denominator and compare the same trial on both builds."""
    data = {}
    for row in rows:
        key = row["name"], int(row["round"]), row[worker]
        if key in data:
            raise ValueError(f"duplicate trial {key}")
        data[key] = flag_value(row, flag)
    results = {}
    for name in names:
        for trial in range(1, ROUNDS + 1):
            try:
                results[name, trial] = tuple(data.pop((name, trial, build)) for build in workers)
            except KeyError as error:
                raise ValueError(f"missing trial {error}") from error
    if data:
        raise ValueError(f"unexpected trial {next(iter(data))}")
    return results


def panels(folder):
    cases = manifest("compact")
    rows = mip.read(folder / "mip-cumulative.tsv")
    [(_, rows)] = groups(rows, cases, ["original"], ROUNDS)
    yield "MILP", pairs(rows, cases, WORKERS, "solver", "accepted")

    with (BENCH / "cblib.tsv").open() as source:
        records = csv.DictReader((s for s in source if not s.startswith("#")), delimiter="\t")
        continuous = {r["name"] for r in records}
    builds = ("before", "after")
    rows = mip.read(folder / "cone-final.tsv")
    for row in rows:
        if float(row["limit"]) != 0.5 or float(row["tolerance"]) != 1e-6:
            raise ValueError("unexpected continuous cone budget")
        check_cone_score(row, mixed=False)
    yield "SOCP", pairs(rows, continuous, builds, "solver", "verified")

    mixed = {r["name"] for r in mip.read(BENCH / "misocp.tsv")}
    # The additional schedule permutations are sensitivity checks.
    rows = [r for r in mip.read(folder / "misocp-final.tsv") if r["column_order"] == "original"]
    for row in rows:
        if (
            float(row["limit"]) != 1
            or float(row["tolerance"]) != 1e-6
            or int(row["node_limit"]) != 100_000
            or (row["solver"], row["method"], row["device"], row["precision"])
            != ("jkopt", "auto", "cpu", "f64")
        ):
            raise ValueError("unexpected mixed cone configuration")
        check_cone_score(row, mixed=True)
    yield "MISOCP", pairs(rows, mixed, builds, "build", "accepted")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="directory with the three paired result tables")
    parser.add_argument("--fail-on-loss", action="store_true", help="exit 1 for any lost pass")
    args = parser.parse_args(argv)
    total = Counter()
    for label, trials in panels(args.folder):
        counts = Counter(trials.values())
        total.update(counts)
        before = counts[True, True] + counts[True, False]
        after = counts[True, True] + counts[False, True]
        print(f"{label} ({len(trials)} pairs, {before} before, {after} after)")
        for state, change in (((False, True), "gains"), ((True, False), "losses")):
            names = Counter(name for (name, _), result in trials.items() if result == state)
            details = [f"{n} ({k})" for n, k in sorted(names.items())]
            print(f"  {sum(names.values())} {change}", *details)
    both = total[True, True]
    lost, gained = total[True, False], total[False, True]
    print(f"{total.total()} pairs, {both + lost} before, {both + gained} after, {lost} losses")
    return int(args.fail_on_loss and lost > 0)


if __name__ == "__main__":
    raise SystemExit(main())
