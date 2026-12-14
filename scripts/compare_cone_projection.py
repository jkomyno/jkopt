"""Compare two compiled cblib harnesses on cones with a known optimum."""

import argparse
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def solve(binary, path, options, tail):
    args = [binary.resolve(), path, "--precision", "f32", "--device", options.device,
            "--tolerance", "1e-4", "--time-limit", str(options.seconds)]
    result = subprocess.run(args, stdout=subprocess.PIPE, text=True,
                            timeout=options.seconds + 30, check=True)
    row, = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
    measures = [float(row[name]) for name in ("primal", "dual", "gap")]
    if (row["status"] != "Optimal" or not all(0 <= value <= 1e-4 for value in measures)
            or not math.isclose(float(row["objective"]), math.sqrt(tail), rel_tol=1e-4)):
        raise ValueError(f"{binary} failed on tail {tail}: {row}")
    return [row[key] for key in ("status", "iterations", "setup_seconds", "seconds",
                                 "primal", "dual", "gap", "objective")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--device", choices=("cpu", "wgpu", "cuda"), default="wgpu")
    parser.add_argument("--tails", type=int, nargs="+", default=[1000, 100000])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--seconds", type=float, default=3)
    options = parser.parse_args()
    if min(options.rounds, *options.tails) < 1 or not 0 < options.seconds < math.inf:
        parser.error("positive rounds, tail lengths and finite time limit required")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "build", "tail", "status", "iterations", "setup_s",
                     "solve_s", "primal", "dual", "gap", "objective"])
    builds = [("before", options.before), ("after", options.after)]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "cone.txt"
        for n in options.tails:
            # Minimize t with (t, 1, ..., 1) in the Lorentz cone.
            path.write_text(f"1 {n + 1} 1 1\n1 -inf inf\n" + "-inf inf\n" * (n + 1)
                            + "0 0 1\n0 0" + " 1" * n + "\n")
            for k in range(options.rounds):
                for label, binary in (builds if k % 2 == 0 else builds[::-1]):
                    writer.writerow([k + 1, label, n, *solve(binary, path, options, n)])
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
