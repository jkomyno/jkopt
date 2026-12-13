"""Validate a complete paired MIPLIB sweep and print per-cohort coverage."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from statistics import fmean, median

MANIFEST = Path(__file__).resolve().parents[1] / "benchmarks" / "miplib.tsv"


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def validate(rows, manifest):
    by_name = {r["name"]: r for r in manifest}
    solvers = sorted({r["solver"] for r in rows})
    if len(solvers) != 2 or "jkopt" not in solvers:
        raise ValueError("expected jkopt and a single comparison solver")
    if len({(r["limit_s"], r["wall_limit_s"]) for r in rows}) != 1:
        raise ValueError("inconsistent time limits")
    counts = Counter((r["name"], r["solver"]) for r in rows)
    expected = Counter((name, s) for name in by_name for s in solvers)
    if counts != expected:
        raise ValueError(f"missing {expected - counts}, unexpected {counts - expected}")
    for r in rows:
        m = by_name[r["name"]]
        if (r["development"], r["reference_status"], r["reference"]) != (
            m["development"],
            m["status"],
            m["objective"],
        ):
            raise ValueError(f"reference differs for {r['name']}")
        passed = (
            not r["check"]
            and r["status"]
            == {"opt": "Optimal", "best": "Optimal", "inf": "Infeasible"}[m["status"]]
            and 0 <= float(r["solve_s"]) <= float(r["limit_s"])
        )
        if int(r["accepted"]) != passed:
            raise ValueError(f"inconsistent acceptance for {r['name']} {r['solver']}")
    return solvers


def summarize(rows):
    # Failures pay the full time limit. Use a one-second shift throughout.
    charged = [
        float(r["solve_s"] if r["accepted"] == "1" else r["limit_s"]) for r in rows
    ]
    shifted = math.expm1(fmean(map(math.log1p, charged)))
    peaks = [float(r["peak_mib"]) for r in rows if r["peak_mib"]]
    return {
        "models": len(rows),
        "accepted": sum(int(r["accepted"]) for r in rows),
        "points": sum(bool(r["objective"]) and not r["check"] for r in rows),
        "checks_failed": sum(bool(r["check"]) for r in rows),
        "shifted_s": f"{shifted:.6f}",
        "rss_samples": len(peaks),
        "median_mib": median(peaks) if peaks else "-",
        "peak_mib": max(peaks, default="-"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sweep", type=Path)
    rows = read(parser.parse_args().sweep)
    solvers = validate(rows, read(MANIFEST))
    for label, dev in [("all", None), ("development", "1"), ("other", "0")]:
        for s in solvers:
            runs = [
                r
                for r in rows
                if r["solver"] == s and (dev is None or r["development"] == dev)
            ]
            print(label, s, *(f"{k}={v}" for k, v in summarize(runs).items()))
            print(" ", dict(sorted(Counter(r["status"] for r in runs).items())))
    failures = [r for r in rows if r["check"]]
    for r in failures:
        print(r["name"], r["solver"], r["check"])
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
