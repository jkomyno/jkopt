"""Audit denominator rows across all three suites and both input orders."""
import csv
from math import gcd
from pathlib import Path
from statistics import median

MODES = ("zero", "hash", "grid", "guided", "plain")


def audit(order):
    cohort = {}
    paths = [Path(f"benchmarks/results/denominator-{s}-{order}.tsv")
             for s in ("development", "stress", "holdout")]
    for path in paths:
        with path.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                name = row["name"]
                if name in cohort:
                    raise ValueError(f"{name} duplicate")
                if row["status"] != "ok":
                    cohort[name] = None
                    continue
                r = {k: int(v) for k, v in row.items() if k not in ("name", "status")}
                d, a, b, f = (r[k] for k in ("dx", "objective_divisor", "forward", "face_divisor"))
                if not (d > 0 and a == d // gcd(d, r["objective"]) and b > 0 and f > 0
                        and b % a == f % b == d % f == 0 and r["base_ns"] <= 10**9):
                    raise ValueError(f"{name} inconsistent divisors")
                for m in MODES:
                    if r[m] < 0 or r[m] % f or (r[m] and r[m+"_ns"] > 150_000_000):
                        raise ValueError(f"{name} invalid {m}")
                    if bool(r[m]) != bool(r[m+"_bytes"]):
                        raise ValueError(f"{name} inconsistent payload")
                cohort[name] = r
    rows = {n:r for n,r in cohort.items() if r}
    print(order, "total", len(cohort), "replayed", len(rows))
    for k in ("objective_divisor", "forward", "face_divisor"):
        print(k, "tight on original", sum(r[k] == r["dx"] for r in rows.values()))
    unresolved = {n:r for n,r in rows.items() if r["face_divisor"] < r["dx"]}
    print("search cohort", len(unresolved))
    for mode in MODES:
        hits = [n for n, r in unresolved.items() if r[mode] == r["face_divisor"]]
        print(mode, "proved minimum", len(hits), hits, "smaller d",
              sum(0 < r[mode] < r["dx"] for r in unresolved.values()),
              "median search ms", round(median(r[mode+"_ns"] for r in unresolved.values())/1e6, 3))
    hits = {n:r for n,r in unresolved.items() if r["grid"] == r["face_divisor"]}
    print("grid payload bytes before and after",
          sum(r["base_bytes"] for r in hits.values()), sum(r["grid_bytes"] for r in hits.values()))
    print("median divisor ms", median(r["divisor_ns"] for r in rows.values())/1e6)
    return {n:(r["objective"], r["dx"], r["face_divisor"], r["grid"]) if r else None
            for n,r in cohort.items()}


if __name__ == "__main__":
    a, b = audit("forward"), audit("reverse")
    if a != b:
        raise SystemExit(f"Changed outcomes {sorted(n for n in a.keys() | b.keys() if a.get(n)!=b.get(n))}")
