"""Audit exact bounds, certified prices and outcomes from cert_repair --dual."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
from pathlib import Path
import sys


def amount(row, num, den):
    scale = int(row[den])
    if scale < 0:
        raise ValueError(f"negative scale for {row['name']}")
    return Fraction(int(row[num]), scale) if scale else None


def audit(path):
    cases = defaultdict(dict)
    times = {}
    with Path(path).open() as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            name, arm = r["name"], r["arm"]
            if arm in cases[name]:
                raise ValueError(f"duplicate {name} {arm}")
            total = int(r["total_ns"])
            times[name, arm] = total
            if total < int(r["shared_ns"]) + int(r["price_ns"]):
                raise ValueError(f"time mismatch {name} {arm}")
            bound = amount(r, "bound_num", "dy")
            first = amount(r, "first_num", "first_dy")
            cost = amount(r, "objective_num", "dx")
            if first is not None and (bound is None or bound < first):
                raise ValueError(f"lost bound {name} {arm}")
            if cost is not None and bound != cost:
                raise ValueError(f"nonzero gap {name} {arm}")
            status = "late" if total > 10**9 else (
                "exact" if cost is not None else "bound" if bound is not None else "abstain")
            if status != r["status"]:
                raise ValueError(f"incorrect status {name} {arm}")
            cases[name][arm] = (status, bound, cost, first, r["via"])
    if not cases:
        raise ValueError("no records")
    stats = defaultdict(Counter)
    solved = defaultdict(set)
    for name, arms in cases.items():
        if set(arms) != {"zero", "rounded", "warm", "cold", "reuse"}:
            raise ValueError(f"incomplete {name}")
        costs = {v[2] for v in arms.values() if v[0] == "exact"}
        if len(costs) > 1:
            raise ValueError(f"objective mismatch {name}")
        for arm, (status, bound, cost, first, via) in arms.items():
            s = stats[arm]
            s[status] += 1
            if status == "exact":
                solved[arm].add(name)
                s[via] += 1
            if status == "late" or bound is None:
                continue
            if first is not None and bound > first:
                s["improved"] += 1
            if costs:
                if bound > min(costs):
                    raise ValueError(f"invalid lower bound {name} {arm}")
                s["tight"] += bound == min(costs)
                s["initial_tight"] += first == min(costs)
    print(path, len(cases), "models")
    for arm, counts in stats.items():
        print(arm, dict(counts))
    baseline = {n for n, rows in cases.items() if rows["reuse"][0] == "exact"
                and rows["reuse"][4] in {"original", "wide"}}
    print("automatic plus fractions", len(baseline))
    print("warm additions", sorted(solved["warm"] - baseline))
    print("reuse additions", sorted(solved["reuse"] - baseline))
    print("warm misses vs automatic plus fractions", sorted(baseline - solved["warm"]))
    paired = Counter()
    for arms in cases.values():
        warm, rounded = arms["warm"], arms["rounded"]
        if (warm[1] is None or rounded[1] is None
                or "late" in {warm[0], rounded[0]}):
            paired["missing"] += 1
        else:
            paired["stronger" if warm[1] > rounded[1] else
                   "weaker" if warm[1] < rounded[1] else "equal"] += 1
    print("warm vs rounded bounds", dict(paired))
    shared = solved["warm"] & baseline
    print("warm faster on", sorted(name for name in shared
                                  if times[name, "warm"] < times[name, "reuse"]),
          "out of", len(shared))
    return set(cases), solved


if __name__ == "__main__":
    (names, fwd), (other, rev) = map(audit, sys.argv[1:])
    if names != other:
        raise ValueError("different cohorts")
    for arm in sorted(fwd.keys() | rev.keys()):
        print(arm, "both", len(fwd[arm] & rev[arm]), "changed", sorted(fwd[arm] ^ rev[arm]))
