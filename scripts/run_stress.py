#!/usr/bin/env python3
"""Run pinned inputs serially, retaining limits and failures in TSV output."""

import argparse
import csv
import gzip
import hashlib
import math
import os
import re
import signal
import subprocess
import sys
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
GAP_TIMES = ("gap_10pct_s", "gap_1pct_s", "gap_0_1pct_s", "gap_0_01pct_s")
FIELDS = [
    "suite",
    "name",
    "task",
    "method",
    "device",
    "precision",
    "tolerance",
    "limit_s",
    "wall_limit_s",
    "node_limit",
    "status",
    "accepted",
    "objective",
    "bound",
    "gap",
    "primal",
    "dual",
    "violation",
    "nodes",
    "iterations",
    "first_incumbent_s",
    "solve_s",
    "wall_s",
    "peak_mib",
]


def cases(group, tier, names, method):
    with (ROOT / "benchmarks" / f"{group}.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if names:
        missing = set(names) - {r["name"] for r in rows}
        if missing:
            raise ValueError(f"unknown inputs {sorted(missing)}")
    for row in rows:
        if names and row["name"] not in names:
            continue
        if not names and int(row["tier"]) > tier:
            continue
        if method == "milp" and row.get("kind") != "milp":
            if names:
                raise ValueError(f"{row['name']} has no integer variables")
            continue
        suffix = ".qps" if group == "convex" else ".mps"
        path = ROOT / ".cache" / "benchmarks" / group / (row["name"] + suffix)
        if group == "netlib":
            data = path.with_suffix(".mps.gz").read_bytes()
            ok = (
                hashlib.sha256(data).hexdigest() == row["sha256"]
                and gzip.decompress(data) == path.read_bytes()
            )
        else:
            with path.open("rb") as f:
                ok = hashlib.file_digest(f, "sha256").hexdigest() == (
                    row.get("mps_sha256") or row["sha256"]
                )
        if not ok:
            raise ValueError(f"{path} does not match manifest")
        yield row, path


def process_counters(stderr):
    """Read the hardware counters reported by macOS /usr/bin/time -l."""
    result = {}
    for name, label in (("instructions", "instructions retired"), ("cycles", "cycles elapsed")):
        if match := re.search(r"(\d+)\s+" + label, stderr):
            result[name] = int(match[1])
    return result


def measure(command, timeout, *, counters=False):
    mac = sys.platform == "darwin"
    start = perf_counter()
    with subprocess.Popen(
        ["/usr/bin/time", "-l" if mac else "-v", *command],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        start_new_session=True,
        env={**os.environ, "LC_ALL": "C"},
    ) as proc:
        try:
            out, err = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.communicate()
            return {"status": "WallLimit", "wall_s": perf_counter() - start}
    run = {"wall_s": round(perf_counter() - start, 6)}
    rss = re.search(
        r"(\d+)\s+maximum resident set size"
        if mac
        else r"Maximum resident set size \(kbytes\):\s*(\d+)",
        err,
    )
    if rss:
        run["peak_mib"] = round(int(rss[1]) / (1048576 if mac else 1024), 2)
    if mac and counters:
        run.update(process_counters(err))
    for line in out.splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        key = parts[0]
        if key == "residuals":
            run.update(
                zip(
                    ("primal", "dual", "gap"),
                    [v.rstrip(",") for v in parts[2::2]],
                    strict=True,
                )
            )
        elif key in ("best", "dual"):
            if parts[1] == "bound":
                run["bound"] = parts[2]
        elif key in (
            "objective",
            "first_incumbent_s",
            *GAP_TIMES,
            "tree_lps", "tree_lp_s", "mir_rounds", "mir_s", "root_bound", "strengthened_bound",
            "iterations",
            "status",
            "nodes",
            "gap",
            "violation",
            "time",
        ):
            run["solve_s" if key == "time" else key] = parts[1]
    if proc.returncode not in (0, 1) or not {"status", "solve_s"} <= run.keys():
        run["status"] = "InputError" if proc.returncode == 2 else "ProcessError"
        print(err[:400], file=sys.stderr)
    return run


def accepted(run, row, task, tol, limit):
    if not 0 <= float(run.get("solve_s", "inf")) <= limit:
        return False
    if task == "milp" and row["mip_status"] == "inf":
        return run["status"] == "Infeasible"
    if run["status"] != "Optimal" or not math.isfinite(
        float(run.get("objective", "nan"))
    ):
        return False
    if task == "milp":
        if not (
            0 <= float(run["violation"]) <= min(1e-8, tol)
            and 0 <= float(run["gap"]) <= tol
        ):
            return False
        ref = row["mip_optimum"]
    else:
        if not all(0 <= float(run[k]) <= tol for k in ("primal", "dual", "gap")):
            return False
        ref = row.get("objective")
    return not ref or abs(float(run["objective"]) - float(ref)) <= tol * max(
        1, abs(float(ref))
    )


def shifted_mean(times):
    return math.expm1(math.fsum(math.log1p(t) for t in times) / len(times))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("group", choices=("stress", "convex", "lots", "netlib"))
    p.add_argument("--names", nargs="+")
    p.add_argument("--tier", type=int, choices=range(4), default=1)
    p.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    p.add_argument(
        "--method",
        choices=("pdhg", "direct", "auto", "simplex", "milp"),
        default="pdhg",
    )
    p.add_argument("--device", choices=("cpu", "wgpu", "cuda"), default="cpu")
    p.add_argument("--precision", choices=("f32", "f64"), default="f64")
    p.add_argument("--tolerance", type=float, default=1e-4)
    p.add_argument("--seconds", type=float, default=1.0)
    p.add_argument("--wall", type=float, default=20.0)
    p.add_argument("--nodes", type=int, default=100000)
    a = p.parse_args()
    if not (0 < a.seconds <= a.wall < math.inf and 0 < a.tolerance < 1 and a.nodes > 0):
        p.error("expected positive finite limits, wall >= seconds and tolerance < 1")
    if not a.binary.is_file():
        p.error(f"build the release binary first ({a.binary})")
    writer = csv.DictWriter(sys.stdout, FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    times = []
    solved = 0
    for row, path in cases(a.group, a.tier, a.names, a.method):
        mip = a.method == "milp"
        task = (
            "milp"
            if mip
            else "relax"
            if row.get("kind") == "milp"
            else "qp"
            if a.group == "convex"
            else "lp"
        )
        cmd = [
            a.binary,
            "solve",
            path,
            "--method",
            a.method,
            "--precision",
            a.precision,
            "--device",
            a.device,
            "--time-limit",
            str(a.seconds),
            "--tolerance",
            str(a.tolerance),
        ]
        if task == "relax":
            cmd.append("--relax")
        if mip:
            cmd.extend(["--node-limit", str(a.nodes)])
        run = measure(cmd, a.wall)
        ok = accepted(run, row, task, a.tolerance, a.seconds)
        run.update(
            suite=row.get("suite", a.group),
            name=row["name"],
            task=task,
            method=a.method,
            device=a.device,
            precision=a.precision,
            tolerance=a.tolerance,
            limit_s=a.seconds,
            wall_limit_s=a.wall,
            node_limit=a.nodes if mip else "",
            accepted=int(ok),
        )
        writer.writerow({k: run.get(k, "") for k in FIELDS})
        sys.stdout.flush()
        solved += ok
        times.append(float(run["solve_s"]) if ok else a.seconds)
    if not times:
        p.error("empty selection")
    print(
        f"{solved}/{len(times)} accepted, shifted mean {shifted_mean(times):.6g} s (1 s shift, failures charged limit)",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
