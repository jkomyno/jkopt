# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare MILP builds with matched limits, defaulting to one node and one iteration."""

import argparse
import csv
import math
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from check_milp import verify
from compare_miplib import MANIFEST, ROOT, TOL, audit, maximizes, solve, unpack


def compare(
    row, before, after, *, nodes=1, iterations=1, seconds=0.25, repeat=1, cache=None
):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / f"{row['name']}.mps"
        if not unpack(row, path, 128 << 20, cache):
            raise ValueError(f"input too large: {path.name}")
        sign = -1 if maximizes(path) else 1
        builds = [("before", before), ("after", after)]
        for trial in range(1, repeat + 1):
            order = builds if trial % 2 else builds[::-1]
            for label, binary in order:
                point = path.with_suffix(f".{trial}.{label}.tsv")
                run = solve(
                    [
                        binary.resolve(),
                        "solve",
                        path,
                        "--method",
                        "milp",
                        "--threads",
                        "1",
                        "--tolerance",
                        str(TOL),
                        "--time-limit",
                        str(seconds),
                        "--node-limit",
                        str(nodes),
                        "--iteration-limit",
                        str(iterations),
                        "--solution",
                        point,
                    ],
                    path,
                    max(6, seconds + 5),
                )
                error = audit(row, run, sign)
                if error or "solve_s" not in run:
                    raise ValueError((row["name"], label, error or run))
                if "objective" in run:
                    with redirect_stdout(sys.stderr):
                        verify(path, point, float(run["objective"]))
                yield [
                    row["name"],
                    label,
                    *[
                        run.get(k, "-")
                        for k in (
                            "status",
                            "objective",
                            "bound",
                            "nodes",
                            "iterations",
                            "solve_s",
                            "wall_s",
                        )
                    ],
                    trial,
                ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--names", nargs="+", required=True)
    parser.add_argument("--seconds", type=float, default=0.25)
    parser.add_argument("--nodes", type=int, default=1)
    parser.add_argument("--iterations", type=int, default=1)
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    if (
        not math.isfinite(args.seconds)
        or min(args.nodes, args.iterations, args.repeat, args.seconds) <= 0
    ):
        parser.error("expected positive finite limits and repeat count")
    with args.manifest.open(newline="") as src:
        rows = {r["name"]: r for r in csv.DictReader(src, delimiter="\t")}
    selected = set(args.names)
    if selected - rows.keys():
        parser.error("unknown MIPLIB name")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "name",
            "build",
            "status",
            "objective",
            "bound",
            "nodes",
            "iterations",
            "solve_s",
            "wall_s",
            "trial",
        ]
    )
    for name, row in rows.items():
        if name in selected:
            out.writerows(
                compare(
                    row,
                    args.before,
                    args.after,
                    nodes=args.nodes,
                    iterations=args.iterations,
                    seconds=args.seconds,
                    repeat=args.repeat,
                    cache=ROOT / ".cache" / "benchmarks" / args.manifest.stem,
                )
            )
            sys.stdout.flush()


if __name__ == "__main__":
    main()
