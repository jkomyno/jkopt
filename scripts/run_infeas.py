#!/usr/bin/env python3
"""Run the infeas harness on MIPLIB 2017 Infeas and Netlib with several builds.

Each build is a compiled `infeas` bench harness (see
benchmarks/harnesses/infeas.rs), given as LABEL=PATH. Jobs are interleaved
across builds, methods and repeats so that machine load affects each build
alike. Every job runs one instance in its own process on one thread.

  python3 scripts/run_infeas.py --suite infeas --build base=PATH --build hsd=PATH \\
      --method pdhg --method auto --time-limit 30 --jobs 4 --out results.tsv
"""

import argparse
import csv
import gzip
import random
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache" / "benchmarks"
COLUMNS = ["suite", "build", "method", "repeat", "name", "rows", "cols", "nnz", "status",
           "verified", "iterations", "restarts", "seconds", "primal", "dual", "gap", "objective"]


def instances(suite: str, cache: Path) -> list[tuple[str, Path]]:
    """(name, compressed or plain MPS path) for a suite."""
    if suite == "infeas":
        with (ROOT / "benchmarks" / "miplib-infeas.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        return [(r["name"], cache / "miplib2017-infeas" / f"{r['name']}.mps.gz") for r in rows]
    if suite == "netlib-infeasible":
        with (ROOT / "benchmarks" / "infeasible.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        return [(r["name"], cache / "infeasible" / f"{r['name']}.mps") for r in rows]
    if suite == "netlib-feasible":
        # All 10 tier-0 LPs and a seeded 10 of the 32 tier-1 LPs.
        with (ROOT / "benchmarks" / "netlib.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        tier0 = [r["name"] for r in rows if r["tier"] == "0"]
        tier1 = sorted(r["name"] for r in rows if r["tier"] == "1")
        names = tier0 + random.Random(2610).sample(tier1, 10)
        return [(n, cache / "netlib" / f"{n}.mps") for n in names]
    raise ValueError(suite)


def plain(path: Path, work: Path) -> Path:
    if path.suffix != ".gz":
        return path
    target = work / path.name.removesuffix(".gz")
    if not target.exists():
        partial = target.with_suffix(".part")
        with gzip.open(path, "rb") as src, partial.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        partial.replace(target)
    return target


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--suite", required=True,
                        choices=["infeas", "netlib-infeasible", "netlib-feasible"])
    parser.add_argument("--build", action="append", required=True, help="LABEL=PATH")
    parser.add_argument("--method", action="append", default=None,
                        help="harness method; LABEL:METHOD restricts it to one build")
    parser.add_argument("--time-limit", type=float, default=30.0)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--only", action="append", help="instance names to keep")
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--work", type=Path, required=True,
                        help="scratch directory for decompressed inputs")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    builds = dict(b.split("=", 1) for b in args.build)
    methods = args.method or ["pdhg"]
    pairs = []
    for label in builds:
        for m in methods:
            owner, _, name = m.rpartition(":")
            if owner in ("", label):
                pairs.append((label, name))
    args.work.mkdir(parents=True, exist_ok=True)
    cases = [(n, plain(p, args.work)) for n, p in instances(args.suite, args.cache)
             if not args.only or n in args.only]

    jobs = []
    for repeat in range(args.repeats):
        order = pairs if repeat % 2 == 0 else pairs[::-1]
        for name, path in cases:
            for label, method in order:
                jobs.append((repeat, name, path, label, method))

    done = set()
    if args.out.exists():
        with args.out.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                done.add((int(r["repeat"]), r["name"], r["build"], r["method"]))
    else:
        args.out.write_text("\t".join(COLUMNS) + "\n")
    jobs = [j for j in jobs if (j[0], j[1], j[3], j[4]) not in done]

    def run(job):
        repeat, name, path, label, method = job
        command = [builds[label], "--method", method, "--time-limit", str(args.time_limit),
                   str(path)]
        try:
            out = subprocess.run(command, capture_output=True, text=True,
                                 timeout=args.time_limit * 4 + 120)
            line = out.stdout.strip().splitlines()[-1] if out.returncode == 0 and out.stdout.strip() else ""
            if not line:
                print(f"{label} {method} {name}: exit {out.returncode}: {out.stderr.strip()[-500:]}",
                      file=sys.stderr, flush=True)
        except subprocess.TimeoutExpired:
            line = ""
        fields = line.split("\t")[1:] if line else ["", "", "", "Crashed", "false"] + [""] * 7
        row = [args.suite, label, method, str(repeat), name] + fields
        with args.out.open("a") as f:
            f.write("\t".join(row) + "\n")
        print(f"{label} {method} {repeat} {name}: {fields[3]} {fields[4]} {fields[7] if len(fields) > 7 else ''}",
              flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, jobs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
