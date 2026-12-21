# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay the branch-pricing timeouts at fixed work with two jkopt binaries."""

import argparse
import csv
import hashlib
import io
import sys
from contextlib import redirect_stdout
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from check_milp import verify
from compare_miplib import MANIFEST, audit, maximizes, unpack
from run_stress import ROOT, measure

PANEL = ROOT / "benchmarks/results/branch-pricing.tsv"
MATCH = (
    "status", "nodes", "iterations", "tree_lps", "mir_rounds", "root_bound",
    "strengthened_bound", "objective", "bound", "point_sha256",
)
METRICS = ("solve_s", "tree_lp_s", "peak_mib")


def rows(path):
    with path.open() as source:
        yield from csv.DictReader(source, delimiter="\t")


def trial(binary, case, path, nodes, steps, sign):
    point = path.with_suffix(".solution")
    point.unlink(missing_ok=True)
    run = measure([
        binary, "solve", path, "--method", "milp", "--threads", "1",
        "--tolerance", "1e-6", "--node-limit", str(nodes),
        "--iteration-limit", str(steps), "--search-stats", "--solution", point,
    ], 60)
    stop = run["status"]
    if stop not in ("NodeLimit", "IterationLimit", "Optimal"):
        raise ValueError(f"{path.stem}: unexpected stop {stop}")
    if (stop == "NodeLimit" and int(run["nodes"]) != nodes) or (
        stop == "IterationLimit" and int(run["iterations"]) != steps
    ):
        raise ValueError(f"{path.stem}: {stop} without reaching the requested limit")
    failure = audit(case, run, sign, gap=1e-6)
    if failure:
        raise ValueError(f"{path.stem}: {failure}")
    # Every model in this panel previously returned an incumbent.
    with redirect_stdout(io.StringIO()):
        verify(path, point, float(run["objective"]))
    run["point_sha256"] = hashlib.sha256(point.read_bytes()).hexdigest()
    return run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--pairs", type=int, default=6)
    parser.add_argument("--names", nargs="+", help="restrict to these panel members")
    parser.add_argument("--samples", action="store_true", help="also emit each solve time")
    args = parser.parse_args()
    if args.pairs <= 0 or args.pairs % 2:
        parser.error("--pairs must be positive and even to balance execution order")
    cases = {r["name"]: r for r in rows(MANIFEST)}
    panel = [r for r in rows(PANEL) if r["solver"] == "weighted" and r["status"] == "TimeLimit"]
    if args.names:
        missing = set(args.names) - {r["name"] for r in panel}
        if missing:
            parser.error(f"not in the timeout panel: {sorted(missing)}")
        panel = [r for r in panel if r["name"] in args.names]
    builds = {"before": args.baseline.resolve(), "after": args.candidate.resolve()}
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    samples = range(args.pairs) if args.samples else ()
    writer.writerow([
        "name", "pairs", "node_limit", "iteration_limit", *MATCH,
        *(f"{label}_{key}" for key in METRICS for label in builds),
        *(f"{label}_s_{i + 1}" for i in samples for label in builds),
    ])
    for index, row in enumerate(panel):
        name = row["name"]
        case = cases[name]
        nodes = max(1, int(row["nodes"]) // 5)
        # One node on cod105 includes an expensive unfinished root LP.
        steps = 1200 if name == "cod105" else 1_000_000_000
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / f"{name}.mps"
            if not unpack(case, path, 128 << 20):
                raise ValueError(f"{name} exceeds the compact panel size limit")
            sign = -1 if maximizes(path) else 1
            runs = {label: [] for label in builds}
            expected = None
            for pair in range(args.pairs):
                order = reversed(builds) if (index + pair) % 2 else builds
                for label in order:
                    result = trial(builds[label], case, path, nodes, steps, sign)
                    # The iteration cap can interrupt the first root LP.
                    actual = {
                        key: result.get(key, "-") if key in ("root_bound", "strengthened_bound")
                        else result[key] for key in MATCH
                    }
                    if expected is not None and actual != expected:
                        changed = [key for key in MATCH if actual[key] != expected[key]]
                        raise ValueError(f"{name} pair {pair + 1} {label} changed {changed}")
                    expected = actual
                    runs[label].append(result)
            writer.writerow([
                name, args.pairs, nodes, steps, *expected.values(),
                *(f"{median(float(r[key]) for r in group):.9g}"
                  for key in METRICS for group in runs.values()),
                *(group[i]["solve_s"] for i in samples for group in runs.values()),
            ])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
