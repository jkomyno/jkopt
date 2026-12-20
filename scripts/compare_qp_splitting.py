# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Run saved Maros bench executables side by side and check every point independently.

Each executable is a `cargo bench --bench maros --no-run` build. Every solve is a
fresh process with one instance, so at most --jobs solves share the machine. In
round r the order of the executables on instance i is rotated by r + i, so load
spikes fall on each build equally often. Every returned point is checked with
the HiGHS reader and the KKT measure of verify_maros.py.
"""

import argparse
import csv
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from compare_netlib import ROOT
from verify_maros import check

FIELDS = ("name", "rows", "cols", "nnz_a", "nnz_q", "status", "iterations", "setup_seconds",
          "seconds", "primal", "dual", "gap", "objective", "objective_error", "backend")


def diagonal(name):
    """Whether the QPS Hessian section has diagonal entries only."""
    section = None
    for line in (ROOT / ".cache/benchmarks/maros" / f"{name}.qps").read_text().splitlines():
        if line and not line[:1].isspace():
            section = line.split()[0]
            continue
        fields = line.split()
        if section in ("QUADOBJ", "QMATRIX", "QSECTION") and len(fields) >= 3:
            if any(fields[0] != row for row in fields[1::2]):
                return False
    return True


def run(binary, case, options, points):
    command = [str(binary), "--only", case, "--max-nnz", str(10**12), "--method", options.method,
               "--time-limit", str(options.time_limit), "--tolerance", str(options.tolerance),
               "--points", str(points)]
    try:
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                text=True, check=False, timeout=3 * options.time_limit + 60)
    except subprocess.TimeoutExpired:
        return {"name": case, "status": "Killed"}
    lines = result.stdout.splitlines()
    if len(lines) < 2:
        return {"name": case, "status": f"Exit {result.returncode}"}
    return dict(zip(FIELDS, lines[1].split("\t"), strict=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs="+", help="label=path of a saved maros bench executable")
    parser.add_argument("--only", nargs="+", help="instance names")
    parser.add_argument("--subset", choices=("all", "diagonal", "nondiagonal"), default="all")
    parser.add_argument("--method", default="pdhg")
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--time-limit", type=float, default=10.0)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=4)
    options = parser.parse_args()
    binaries = dict(item.split("=", 1) for item in options.binaries)
    with (ROOT / "benchmarks/maros.tsv").open() as f:
        cases = {row["name"]: row for row in csv.DictReader(f, delimiter="\t")}
    names = [name for name in cases if options.only is None or name in options.only]
    kind = {name: "diagonal" if diagonal(name) else "nondiagonal" for name in names}
    names = [name for name in names if options.subset in ("all", kind[name])]
    labels = list(binaries)
    jobs = []
    for trial in range(options.rounds):
        for index, name in enumerate(names):
            shift = (trial + index) % len(labels)
            jobs.extend((trial + 1, label, name) for label in labels[shift:] + labels[:shift])
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "build", "name", "kind", "tolerance", "limit", "status",
                     "iterations", "setup_seconds", "seconds", "total_seconds", "primal", "dual",
                     "gap", "kkt_primal", "kkt_dual", "kkt_gap", "objective_error", "verified"])
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(options.jobs) as pool:
        directory = Path(tmp)

        def solve(job):
            trial, label, name = job
            points = directory / f"{label}-{trial}"
            points.mkdir(exist_ok=True)
            return job, run(binaries[label], name, options, points), points

        for (trial, label, name), row, points in pool.map(solve, jobs):
            kkt = (math.inf,) * 5
            if (points / f"{name}.tsv").exists():
                try:
                    kkt = check(cases[name], points, directory / f"{label}-{trial}-{name}.mps")
                except (OSError, ValueError) as error:
                    print(f"{name}: {error}", file=sys.stderr)
            seconds = float(row.get("seconds") or "nan")
            setup = float(row.get("setup_seconds") or "nan")
            total = setup + seconds
            verified = (row["status"] == "Optimal" and total <= options.time_limit
                        and all(math.isfinite(v) and v <= options.tolerance for v in kkt[:3]))
            writer.writerow([trial, label, name, kind[name], options.tolerance,
                             options.time_limit, row["status"], row.get("iterations", ""),
                             setup, seconds, total, row.get("primal", ""), row.get("dual", ""),
                             row.get("gap", ""), *kkt[:3], kkt[4], verified])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
