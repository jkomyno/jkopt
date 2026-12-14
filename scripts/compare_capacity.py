"""Alternate two jkopt builds on seeded capacity problems with exact objective checks."""

import argparse
import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def model(seed, n, path):
    rng = random.Random(seed)
    weights = [rng.randint(12, 100) for _ in range(n)]
    values = [w + rng.randint(1, 6) for w in weights]
    capacity = sum(weights) // 2
    # The checker indexes by profit and minimizes weight. The solver indexes
    # by capacity and maximizes profit.
    minimum = [0]
    for w, v in zip(weights, values):
        prev = minimum
        minimum = prev + [capacity + 1] * v
        for k, old in enumerate(prev):
            minimum[k + v] = min(minimum[k + v], old + w)
    best = max(k for k, weight in enumerate(minimum) if weight <= capacity)
    lines = ["NAME knapsack", "ROWS", " N obj", " L cap", "COLUMNS"]
    lines.extend(f" x{j} obj {-v} cap {w}" for j, (w, v) in enumerate(zip(weights, values)))
    lines.extend(["RHS", f" r cap {capacity}", "BOUNDS"])
    lines.extend(f" BV b x{j}" for j in range(n))
    path.write_text("\n".join([*lines, "ENDATA", ""]))
    return -best, weights, values, capacity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--seeds", type=int, default=20)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if min(args.seeds, args.rounds) < 1:
        parser.error("positive seeds and rounds required")
    builds = [("before", args.before.resolve()), ("after", args.after.resolve())]
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["round", "seed", "n", "build", "optimum", "status", "objective", "bound", "nodes", "iterations", "seconds"])
    incomplete = False
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.mps"
        solution = Path(tmp) / "point"
        for n in (16, 32, 64, 128):
            for seed in range(args.seeds):
                optimum, weights, values, capacity = model(seed, n, path)
                for trial in range(args.rounds):
                    for label, binary in builds[::(-1) ** (seed + trial)]:
                        solution.unlink(missing_ok=True)
                        run = subprocess.run(
                            [binary, "solve", path, "--method", "milp", "--node-limit", "4096",
                             "--time-limit", "0.25", "--tolerance", "1e-8", "--solution", solution],
                            capture_output=True, text=True, timeout=5, check=False,
                        )
                        if run.returncode not in (0, 1):
                            raise RuntimeError(run.stderr)
                        d = dict(line.split(maxsplit=1) for line in run.stdout.splitlines())
                        bound = d.get("best", "bound -inf").split()[-1]
                        if not float(bound) <= optimum:
                            raise ValueError((seed, n, label, bound, optimum))
                        if "objective" in d:
                            point = dict(line.split() for line in solution.read_text().splitlines())
                            x = [float(point[f"x{j}"]) for j in range(n)]
                            cost = -sum(v * a for v, a in zip(values, x))
                            if (not all(a in (0, 1) for a in x)
                                    or sum(w * a for w, a in zip(weights, x)) > capacity
                                    or cost != float(d["objective"]) or cost < optimum):
                                raise ValueError((seed, n, label, x))
                        if d["status"] == "Optimal":
                            if float(d["objective"]) != optimum or float(bound) <= optimum - 1:
                                raise ValueError((seed, n, label, d, optimum))
                        else:
                            incomplete = True
                        out.writerow([trial + 1, seed, n, label, optimum, d["status"],
                                      d.get("objective", "-"), bound, d["nodes"], d["iterations"],
                                      d["time"].split()[0]])
    return int(incomplete)


if __name__ == "__main__":
    sys.exit(main())
