# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0"]
# ///
"""Replay fleet schedules in two MPS orders and audit points against HiGHS."""

import argparse
import csv
from itertools import groupby
from pathlib import Path
import subprocess
import sys
import tempfile

import fleet


def reverse(model):
    rows, rest = model.split("COLUMNS\n")
    head, body = rows.split(" N cost\n")
    columns, rhs = rest.split("RHS\n")
    groups = [list(g) for _, g in groupby(columns.splitlines(True), lambda line: line.split()[0])]
    text = (head + " N cost\n" + "".join(body.splitlines(True)[::-1]) + "COLUMNS\n"
            + "".join(line for group in reversed(groups) for line in group) + "RHS\n" + rhs)
    if sorted(text.splitlines()) != sorted(model.splitlines()):
        raise ValueError("permutation changed coefficients")
    return text


def solve(binary, case, path, reference):
    output = path.with_suffix(".tsv")
    output.unlink(missing_ok=True)
    proc = subprocess.run(
        [binary.resolve(), "solve", path, "--method", "milp", "--node-limit", "1000000",
         "--time-limit", ".25", "--tolerance", "1e-6", "--solution", output],
        capture_output=True, text=True, timeout=5,
    )
    if proc.returncode not in (0, 1) or not output.exists():
        raise ValueError((proc.returncode, proc.stderr, proc.stdout))
    lines = proc.stdout.replace("best bound", "bound").splitlines()
    result = {t[0]: t[1] for line in lines if len(t := line.split()) > 1}
    x = {k: float(v) for k, v in (line.split() for line in output.read_text().splitlines())}
    value = fleet.audit(case, x, float(result["objective"]))[0]
    bound = float(result["bound"])
    if not bound <= reference + 1e-6 or not value >= reference - 1e-6:
        raise ValueError((value, bound, reference))
    if result["status"] == "Optimal" and abs(value - reference) > 1e-6:
        raise ValueError((result, reference))
    return result["status"], value, bound, int(result["nodes"]), float(result["time"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--fresh", type=int, nargs="+", default=[7401],
                        help="first seeds of additional seed blocks")
    parser.add_argument("--count", type=int, default=100, help="size of each fresh block")
    parser.add_argument("--share-first-pair", action="store_true",
                        help="vehicles 0 and 1 cannot run jobs at the same time")
    parser.add_argument("--shape", type=int, nargs=3, metavar=("VEHICLES", "JOBS", "SLOTS"),
                        default=(5, 24, 12), help="fleet size, job count and schedule horizon")
    parser.add_argument("--no-reference-presolve", action="store_true",
                        help="disable HiGHS presolve for the untimed reference only")
    parser.add_argument("--fresh-only", action="store_true", help="omit the historical panel")
    args = parser.parse_args()
    presolve = "off" if args.no_reference_presolve else "choose"
    vehicles, jobs, slots = args.shape
    if args.count < 1 or (args.share_first_pair and vehicles < 2):
        parser.error("require positive block size and two vehicles for shared slots")
    if vehicles < 1 or jobs < vehicles or slots < 3:
        parser.error("require at least one vehicle, one job per vehicle and three slots")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    stats = ["status", "cost", "bound", "nodes", "seconds"]
    writer.writerow(["seed", "reversed", "reference", *["previous_" + k for k in stats], *stats])
    seeds = [] if args.fresh_only else [
        *range(2001, 2007), *range(3001, 3007), *range(4001, 4007),
        *range(5001, 5101), *range(6001, 6101),
    ]
    for start in args.fresh:
        seeds.extend(range(start, start + args.count))
    if len(set(seeds)) != len(seeds):
        parser.error("seed blocks must be disjoint from one another and the historical panel")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "problem.mps"
        for seed in seeds:
            case = fleet.generate(seed, vehicles, jobs, slots)
            if args.share_first_pair:
                case = case._replace(share_first_pair=True)
            model = fleet.mps(case)
            path.write_text(model)
            ref = fleet.highs(path, 3, 1000000, presolve=presolve)
            if ref.status == "TimeLimit":
                # The reference runs outside both timed trials. Allow
                # harder shared-slot schedules a longer proof attempt.
                ref = fleet.highs(path, 30, 1000000, presolve=presolve)
            if ref.status != "Optimal":
                raise ValueError((seed, ref.status))
            cost = fleet.audit(case, ref.point, ref.objective)[0]
            for order, text in enumerate((model, reverse(model))):
                path.write_text(text)
                labels = ["before", "after"]
                if (order + seed) % 2:
                    labels.reverse()
                results = {label: solve(getattr(args, label), case, path, cost) for label in labels}
                writer.writerow([seed, order, cost, *results["before"], *results["after"]])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
