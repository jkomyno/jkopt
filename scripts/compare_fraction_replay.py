"""Audit paired cert_repair --fractions output and compare two input orders."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
import sys


def audit(path):
    runs = defaultdict(dict)
    counts = Counter()
    objectives = {}
    with open(path) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name, method = row["name"], row["method"]
            if method in runs[name]:
                raise ValueError(f"{name} duplicate {method}")
            runs[name][method] = row
            counts[method, row["status"]] += 1
            base = int(runs[name]["original"]["total_ns"] if method == "retry"
                       else row["shared_ns"])
            total = int(row["total_ns"])
            if total < base + int(row["proposal_ns"]) + int(row["replay_ns"]):
                raise ValueError(f"{name} {method} missing time")
            if (total > 1_000_000_000) != (row["status"] == "late"):
                raise ValueError(f"{name} {method} deadline mismatch")
            if row["status"] == "exact":
                if int(row["x"]) <= 0 or int(row["y"]) <= 0:
                    raise ValueError(f"{name} invalid scale")
                cost = Fraction(int(row["objective_num"]), int(row["x"]))
                if objectives.setdefault(name, cost) != cost:
                    raise ValueError(f"{name} objective mismatch")
    if not runs:
        raise ValueError("empty input")
    for name, results in runs.items():
        expected = {"original"}
        if results["original"]["status"] not in ("exact", "late"):
            expected.update(("retry", "cf_strict", "cf_scaled", "cf_wide", "blocks"))
        if set(results) != expected or len({r["shared_ns"] for r in results.values()}) != 1:
            raise ValueError(f"{name} unmatched runs")
    print(path, len(runs), "LPs", dict(counts))
    print("added", sorted(n for n, r in runs.items()
                          if r.get("retry", {}).get("status") == "exact"))
    return {(n, m): (r["status"], r["objective_num"], r["x"], r["y"])
            for n, group in runs.items() for m, r in group.items()}


if __name__ == "__main__":
    first, second = map(audit, sys.argv[1:])
    if first != second:
        raise SystemExit("Results differ between orders")
