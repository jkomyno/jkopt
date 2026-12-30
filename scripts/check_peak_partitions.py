"""Audit planted peak optima or compare incumbents on random load matrices."""

import argparse
import csv
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path

SHAPES = ((5,) * 5, (6,) * 5, (7, 6, 6, 6, 6), (4, 7, 7, 7, 7), (8, 8, 8, 8))


def instance(seed, sizes, dimensions=24):
    """Plant one group at T and the rest at T−1 so the rounded-up mean proves T."""
    rng = random.Random(seed)
    totals = [rng.randrange(16, 33) for _ in range(dimensions)]
    weights = []
    for g, size in enumerate(sizes):
        group = [[1] * dimensions for _ in range(size)]
        for r, total in enumerate(totals):
            for _ in range(total - size - int(g > 0)):
                group[rng.randrange(size)][r] += 1
        if any(
            sum(col) != target - int(g > 0)
            for col, target in zip(zip(*group, strict=True), totals, strict=True)
        ):
            raise ValueError("the planted group does not meet its resource totals")
        weights.extend(group)
    rng.shuffle(weights)
    assert all(
        (sum(col) + len(sizes) - 1) // len(sizes) == t
        for col, t in zip(zip(*weights), totals)
    )
    return weights, sum(t - 2 for t in totals)


def mps(weights, sizes):
    rows = ["NAME peak", "ROWS", " N cost"]
    rhs, columns, bounds = [], [], []
    for i in range(len(weights)):
        rows.append(f" E j{i}")
        rhs.append(f" rhs j{i} 1")
    for g, size in enumerate(sizes):
        rows.append(f" E g{g}")
        rhs.append(f" rhs g{g} {size}")
        for i, job in enumerate(weights):
            x = f"x{g}_{i}"
            columns.extend([f" {x} j{i} 1", f" {x} g{g} 1"])
            bounds.append(f" BV b {x}")
            columns.extend(f" {x} l{g}_{r} {-w}" for r, w in enumerate(job))
    for r in range(len(weights[0])):
        columns.append(f" p{r} cost 1")
        for g in range(len(sizes)):
            rows.append(f" G l{g}_{r}")
            rhs.append(f" rhs l{g}_{r} -2")
            columns.append(f" p{r} l{g}_{r} 1")
    return "\n".join(
        [*rows, "COLUMNS", *columns, "RHS", *rhs, "BOUNDS", *bounds, "ENDATA", ""]
    )


def audit(point, weights, sizes):
    x = dict(line.split() for line in point.read_text().splitlines())
    counts = [0] * len(sizes)
    loads = [[0] * len(weights[0]) for _ in sizes]
    for i, job in enumerate(weights):
        assignment = [float(x[f"x{g}_{i}"]) for g in range(len(sizes))]
        if any(v not in (0, 1) for v in assignment) or sum(assignment) != 1:
            raise ValueError(f"invalid assignment of job {i}")
        g = assignment.index(1)
        counts[g] += 1
        for r, w in enumerate(job):
            loads[g][r] += w
    peaks = [float(x[f"p{r}"]) for r in range(len(weights[0]))]
    if counts != list(sizes) or peaks != [max(0, max(col) - 2) for col in zip(*loads)]:
        raise ValueError("invalid group sizes or peak costs")
    return sum(peaks)


def solve(binary, path, weights, sizes, optimum, seconds):
    point = path.with_suffix(".tsv")
    point.unlink(missing_ok=True)
    command = [
        binary.resolve(),
        "solve",
        path,
        "--method",
        "milp",
        "--threads",
        "1",
        "--node-limit",
        "1",
        "--time-limit",
        str(seconds),
        "--tolerance",
        "1e-6",
        "--solution",
        point,
    ]
    try:
        run = subprocess.run(
            command, check=False, text=True, capture_output=True, timeout=seconds + 10
        )
        lines = run.stdout.replace("best bound", "bound").splitlines()
        fields = {a[0]: a[1] for line in lines if len(a := line.split()) > 1}
        status = fields["status"]
        value = float(fields["objective"])
        bound = float(fields["bound"]) if "bound" in fields else None
        gap = float(fields["gap"]) if "gap" in fields else None
        elapsed = float(fields["time"])
        valid = (
            run.returncode == int(status != "Optimal")
            and status in {"Optimal", "TimeLimit", "NodeLimit"}
            and 0 <= elapsed < math.inf
            and audit(point, weights, sizes) == value
            and (optimum is None or value >= optimum)
            and (status != "Optimal" or value == bound)
        )
        if bound is None:
            valid &= gap is None
        else:
            expected = (value - bound) / max(1.0, abs(value))
            valid &= (
                math.isfinite(bound)
                and bound <= value
                and (optimum is None or bound <= optimum + 1e-8)
                and gap is not None
                and math.isclose(gap, expected, abs_tol=1e-10)
            )
        if not valid:
            print(run.stderr, run.stdout, file=sys.stderr)
        return (
            status,
            value,
            bound,
            gap,
            int(fields["nodes"]),
            elapsed,
            int(elapsed <= seconds),
            int(valid),
        )
    except (OSError, KeyError, ValueError, subprocess.TimeoutExpired) as error:
        print(error, file=sys.stderr)
        return "Error", None, None, None, None, None, 0, 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path, nargs="+")
    parser.add_argument("--seed", type=int, default=261201)
    parser.add_argument("--count", type=int, default=3)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument(
        "--random-resources",
        type=int,
        choices=range(1, 33),
        help="use independent loads with no planted optimum",
    )
    parser.add_argument("--seconds", type=float, default=0.4)
    args = parser.parse_args()
    if min(args.count, args.rounds) < 1 or not 0 < args.seconds < math.inf:
        parser.error("count, rounds and seconds must be positive")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "trial",
            "build",
            "seed",
            "sizes",
            "limit",
            "optimum",
            "status",
            "objective",
            "bound",
            "gap",
            "nodes",
            "seconds",
            "on_time",
            "checked",
        ]
    )
    failures = 0
    intervals = {}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "peak.mps"
        for trial in range(args.rounds):
            for shape, sizes in enumerate(SHAPES):
                for seed in range(args.seed, args.seed + args.count):
                    if args.random_resources:
                        rng = random.Random(seed)
                        weights = [
                            [rng.randrange(1, 9) for _ in range(args.random_resources)]
                            for _ in range(sum(sizes))
                        ]
                        optimum = None
                    else:
                        weights, optimum = instance(seed, sizes)
                    path.write_text(mps(weights, sizes))
                    builds = list(enumerate(args.binaries))
                    if (trial + shape + seed) % 2:
                        builds.reverse()
                    for index, binary in builds:
                        result = solve(
                            binary, path, weights, sizes, optimum, args.seconds
                        )
                        failures += not result[-1]
                        if result[-1]:
                            lo, hi = intervals.get((shape, seed), (-math.inf, math.inf))
                            if result[2] is not None:
                                lo = max(lo, result[2])
                            intervals[shape, seed] = lo, min(hi, result[1])
                        writer.writerow(
                            [
                                trial + 1,
                                index,
                                seed,
                                ",".join(map(str, sizes)),
                                args.seconds,
                                optimum,
                                *result,
                            ]
                        )
                        sys.stdout.flush()
    for key, (lo, hi) in intervals.items():
        if lo > hi:
            print(f"{key} bound {lo} exceeds a checked point {hi}", file=sys.stderr)
            failures += 1
    print(f"{failures} failed checks", file=sys.stderr)
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
