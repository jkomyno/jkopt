#!/usr/bin/env python3
"""Summarize result files written by scripts/run_infeas.py.

An instance counts as solved when the expected outcome is reported and
verified: a Farkas ray that passes Certificate::verify for a primal-
infeasible LP, a verified recession direction for an unbounded one and an
optimal point within the tolerance for a feasible one. A run that is not
solved is charged the time limit in SGM10, the geometric mean of time plus
10 s, minus 10 s. Repeats are combined per instance by the median time; an
instance counts as solved only when every repeat solved it.
"""

import argparse
import csv
import math
import statistics
import sys
from collections import defaultdict


def expected(suite: str, name: str) -> str:
    if suite == "netlib-feasible":
        return "Optimal"
    return "Unbounded" if name.endswith("_ub") else "Infeasible"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="+")
    parser.add_argument("--time-limit", type=float, default=30.0)
    args = parser.parse_args()

    runs = defaultdict(list)
    for path in args.results:
        with open(path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                kind = "dual" if r["name"].endswith("_ub") else "primal"
                runs[(r["suite"], kind, r["build"], r["method"], r["name"])].append(r)

    table = defaultdict(lambda: defaultdict(int))
    logs = defaultdict(list)
    for (suite, kind, build, method, name), rows in sorted(runs.items()):
        key = (suite, kind, build, method)
        want = expected(suite, name)
        good = [r["status"] == want and r["verified"] == "true" for r in rows]
        table[key]["instances"] += 1
        table[key]["solved"] += all(good)
        table[key]["flaky"] += any(good) and not all(good)
        statuses = {r["status"] for r in rows}
        if want != "Optimal" and "Optimal" in statuses:
            table[key]["optimal_on_no_optimum"] += 1
        for s in statuses - {want, "TimeLimit", "Optimal"}:
            table[key][s] += 1
        if "TimeLimit" in statuses:
            table[key]["TimeLimit"] += 1
        times = [float(r["seconds"]) if ok else args.time_limit for r, ok in zip(rows, good)]
        logs[key].append(math.log(statistics.median(times) + 10.0))

    columns = ["instances", "solved", "flaky", "optimal_on_no_optimum", "TimeLimit",
               "NumericalError", "Crashed"]
    print("| suite | class | build | method | " + " | ".join(columns) + " | SGM10 s |")
    print("|" + " --- |" * (len(columns) + 5))
    for key in sorted(table):
        sgm = math.exp(sum(logs[key]) / len(logs[key])) - 10.0
        cells = [str(table[key].get(c, 0)) for c in columns]
        print("| " + " | ".join(key) + " | " + " | ".join(cells) + f" | {sgm:.2f} |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
