"""Recount strict passes on the five original-order pairs per model."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from statistics import median

from check_miplib_nodes import limits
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


def paired_rows(rows, names, workers, worker):
    """Keep failures in the denominator and compare the same trial on both builds."""
    data = {}
    for row in rows:
        key = row["name"], int(row["round"]), row[worker]
        if key in data:
            raise ValueError(f"duplicate trial {key}")
        data[key] = row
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


def pairs(rows, names, workers, worker, flag):
    return {key: tuple(flag_value(row, flag) for row in pair)
            for key, pair in paired_rows(rows, names, workers, worker).items()}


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


def fixed_nodes(rows, source):
    """Check all paired replays against the original shared timeout counts."""
    cases = manifest("compact")
    [(_, timed)] = groups(source, cases, ["original"], ROUNDS)
    caps = limits(timed)
    if not caps or {r["name"] for r in rows} != caps.keys():
        raise ValueError("expected every shared timeout in the node replay")
    selected = {name: cases[name] for name in caps}
    seconds = float(rows[0]["limit_s"])
    [(_, data)] = groups(rows, selected, ["original"], ROUNDS, seconds=seconds)
    for row in data:
        name = row["name"]
        cap = caps[name]
        count = int(row["nodes"])
        finished = row["status"] == "Optimal" and 0 <= count <= cap
        stopped = row["status"] == "NodeLimit" and count == cap
        if not (int(row["node_limit"]) == cap and (finished or stopped) and mip.on_time(row)):
            raise ValueError(f"unfinished or mismatched node replay for {name}")
        if row["sense"] not in ("min", "max") or not mip.usable(row, "bound"):
            raise ValueError(f"unchecked bound in node replay for {name}")
        if row["objective"]:
            cost, bound = float(row["objective"]), float(row["bound"])
            gap = (cost - bound) / max(1., abs(cost))
            if row["sense"] == "max":
                gap = -gap
            if not mip.usable(row, "gap") or not math.isclose(float(row["gap"]), gap, abs_tol=1e-14):
                raise ValueError(f"inconsistent gap for {name}")
        elif row["gap"] or finished:
            raise ValueError(f"missing point for {name}")
    return list(paired_rows(data, caps, WORKERS, "solver").values())


def node_counts(replays, field):
    counts = Counter()
    for before, after in replays:
        if before["sense"] != after["sense"]:
            raise ValueError("inconsistent objective senses")
        if before[field] and after[field]:
            counts[mip.verdict(after, before, field)] += 1
        elif before[field] or after[field]:
            counts["lost" if before[field] else "new"] += 1
        else:
            counts["missing"] += 1
    return counts


def equal_nodes(replays):
    """Omit a model from all rounds if either build closed it before the cap."""
    early = {row["name"] for pair in replays for row in pair
             if int(row["nodes"]) < int(row["node_limit"])}
    return [pair for pair in replays if pair[0]["name"] not in early]


def report_nodes(replays):
    lost = sum(int(a["accepted"]) > int(b["accepted"]) for a, b in replays)
    print(f"Fixed node limits ({len(replays)} pairs, {lost} lost passes)")
    for field in ("objective", "bound", "gap"):
        counts = node_counts(replays, field)
        print(f"  {field}", *(f"{k}={v}" for k, v in sorted(counts.items())))
        lost += counts["loss"] + counts["lost"]
    for label, results in (("all", replays), ("equal nodes", equal_nodes(replays))):
        if not results:
            continue
        totals = [[0.] * ROUNDS for _ in WORKERS]
        for pair in results:
            for times, row in zip(totals, pair, strict=True):
                times[int(row["round"]) - 1] += float(row["solve_s"])
        a, b = totals
        change = f"{median(y / x - 1 for x, y in zip(a, b)):+.2%}" if all(a) else "n/a"
        print(f"  {label} ({len(results) // ROUNDS} models), median totals "
              f"{median(a):.4f} s and {median(b):.4f} s, median paired change {change}")
    return bool(lost)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="directory with the three paired result tables")
    parser.add_argument("--node-source", type=Path, help="compact sweep that set the mip-nodes.tsv limits")
    parser.add_argument("--fail-on-loss", action="store_true",
                        help="fail on a lost pass or a worse cost, bound or gap in a requested node replay")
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
    node_loss = False
    if args.node_source:
        rows = mip.read(args.folder / "mip-nodes.tsv")
        node_loss = report_nodes(fixed_nodes(rows, mip.read(args.node_source)))
    return int(args.fail_on_loss and (lost > 0 or node_loss))


if __name__ == "__main__":
    raise SystemExit(main())
