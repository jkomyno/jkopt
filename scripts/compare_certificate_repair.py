"""Audit the standalone cert_repair TSV and report paired coverage and costs."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from statistics import median

ARMS = ("normal", "raw", "fold", "full", "priority")
PARTS = ("setup_ns", "search_ns", "replay_ns", "fallback_ns")


def audit(path):
    cases = defaultdict(dict)
    with open(path, newline="") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            name, arm = r["name"], r["arm"]
            if arm not in ARMS or arm in cases[name]:
                raise ValueError(f"{name} duplicate or unknown arm {arm}")
            total = int(r["total_ns"])
            if total != sum(int(r[k]) for k in PARTS):
                raise ValueError(f"{name} {arm} missing elapsed time")
            exact = r["status"] == "exact"
            if r["verified_ns"] != (str(total) if exact else "-"):
                raise ValueError(f"{name} {arm} inconsistent time to optimum")
            if (total > 1_000_000_000) != (r["status"] == "late"):
                raise ValueError(f"{name} {arm} incorrect deadline classification")
            if exact and (r["via"] == "-" or r["integral"] != "true"):
                raise ValueError(f"{name} {arm} missing certificate route")
            if r["edits"] != "-":
                edits = int(r["edits"])
                bound = max(int(r["unsigned"]), int(r["signed"]))
                if edits < bound or (edits == bound) != (r["minimum"] == "true"):
                    raise ValueError(f"{name} {arm} invalid minimum claim")
            cases[name][arm] = r

    if not cases:
        raise ValueError("empty results")
    print("parsed", len(cases))
    for name, runs in cases.items():
        if set(runs) != set(ARMS) or len({r["integral"] for r in runs.values()}) != 1:
            raise ValueError(f"{name} unmatched runs")
        costs = {
            Fraction(int(r["objective_num"]), int(r["dx"]))
            for r in runs.values() if r["status"] == "exact"
        }
        if len(costs) > 1:
            raise ValueError(f"{name} inconsistent optimal costs")
        if name in ("decomp2", "neos-3004026-krka"):
            cost, edits = (-160, 691) if name == "decomp2" else (0, 2145)
            for arm in ("full", "priority"):
                r = runs[arm]
                if (costs != {cost} or r["status"] != "exact" or r["minimum"] != "true"
                        or r["dx"] != "30" or r["dy"] != "1" or int(r["edits"]) != edits):
                    raise ValueError(f"{name} failed calibration")
    return {n: a for n, a in cases.items() if a["normal"]["integral"] == "true"}


def summary(cases):
    print("integral cases", len(cases))
    covered = {}
    primary = {}
    for arm in ARMS:
        runs = [r[arm] for r in cases.values()]
        covered[arm] = {r["name"] for r in runs if r["status"] == "exact"}
        primary[arm] = {r["name"] for r in runs if r["via"] != "fallback"} & covered[arm]
        if arm in ("full", "priority"):
            print(arm, "attempts, rejected, searches",
                  [sum(int(r[k]) for r in runs) for k in ("attempts", "rejected", "searches")])
        times = [int(r["verified_ns"]) / 1e6 for r in runs if r["status"] == "exact"]
        routes = Counter(r["via"] for r in runs if r["status"] == "exact")
        print(arm, "verified", len(times), "median verified ms", round(median(times), 3) if times else "-",
              "routes", dict(routes), "late", sum(r["status"] == "late" for r in runs))
    print("priority vs full slower ms", {
        name: round((int(cases[name]["priority"]["total_ns"]) -
                     int(cases[name]["full"]["total_ns"])) / 1e6, 3)
        for name in sorted(covered["priority"] & covered["full"])
        if int(cases[name]["priority"]["total_ns"]) > int(cases[name]["full"]["total_ns"])
    })
    for label, sets in (("primary", primary), ("end-to-end", covered)):
        base = sets["raw"] | sets["fold"]
        union = base | sets["full"]
        print(label, "raw + fold union", len(base), "with full", len(union))
        print("either repair added", sorted((sets["full"] | sets["priority"]) - base))
        print("priority beyond union", sorted(sets["priority"] - union))
        print("priority missing from union", sorted(union - sets["priority"]))
    for arm in ARMS[1:]:
        common = covered[arm] & covered["normal"]
        diffs = {n: (int(cases[n][arm]["total_ns"]) - int(cases[n]["normal"]["total_ns"])) / 1e6
                 for n in common}
        print(arm, "lost vs normal", sorted(covered["normal"] - covered[arm]),
              "gained", sorted(covered[arm] - covered["normal"]),
              "slower on common", sum(d > 0 for d in diffs.values()), "/", len(common),
              "median paired delta ms", round(median(diffs.values()), 3) if common else "-")


if __name__ == "__main__":
    for filename in sys.argv[1:]:
        print(filename)
        summary(audit(filename))
