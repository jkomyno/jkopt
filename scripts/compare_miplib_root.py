# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare MILP builds with matched limits, defaulting to one node and one iteration."""

import argparse
import csv
import math
import random
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from check_milp import verify
from compare_miplib import MANIFEST, ROOT, TOL, audit, maximizes, solve, unpack


def reorder_rows(source, target, order):
    """Permute only named constraints. Keep objective rows and comments in place."""
    lines = source.read_bytes().splitlines(keepends=True)
    positions = []
    inside = False
    for i, line in enumerate(lines):
        if line.startswith(b"*") or not line.strip():
            continue
        token = line.split(None, 1)[0].upper()
        if not line[:1].isspace():
            if inside:
                break
            inside = token == b"ROWS"
        elif inside and token in (b"E", b"G", b"L"):
            positions.append(i)
    if not positions:
        raise ValueError(f"no constraint rows in {source.name}")
    rows = [lines[i] for i in positions]
    if order == "reverse":
        rows.reverse()
    else:
        random.Random(int(order)).shuffle(rows)
    for i, row in zip(positions, rows, strict=True):
        lines[i] = row
    target.write_bytes(b"".join(lines))


def compare(
    row,
    before,
    after,
    *,
    nodes=1,
    iterations=1,
    seconds=0.25,
    repeat=1,
    cache=None,
    row_order=None,
    gap=None,
):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / f"{row['name']}.mps"
        if not unpack(row, path, 128 << 20, cache):
            raise ValueError(f"input too large: {path.name}")
        sign = -1 if maximizes(path) else 1
        original = path
        if row_order is not None:
            path = path.with_suffix(".reordered.mps")
            reorder_rows(original, path, row_order)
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
                        str(TOL if gap is None else gap),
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
                error = audit(row, run, sign, gap=gap)
                if error or "solve_s" not in run:
                    raise ValueError((row["name"], label, error or run))
                if "objective" in run:
                    with redirect_stdout(sys.stderr):
                        verify(original, point, float(run["objective"]))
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
                    *([row_order] if row_order is not None else []),
                    *([gap] if gap is not None else []),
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
    parser.add_argument("--row-order", help="reverse or an integer shuffle seed")
    parser.add_argument("--gap", type=float, help="shared MIP gap target (default legacy 1e-8)")
    args = parser.parse_args()
    if args.gap is not None and not 0 < args.gap < 1:
        parser.error("--gap must be between zero and one")
    if args.row_order not in (None, "reverse"):
        try:
            int(args.row_order)
        except ValueError:
            parser.error("--row-order must be reverse or an integer seed")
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
            *(["row_order"] if args.row_order is not None else []),
            *(["target_gap"] if args.gap is not None else []),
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
                    row_order=args.row_order,
                    gap=args.gap,
                    cache=ROOT / ".cache" / "benchmarks" / args.manifest.stem,
                )
            )
            sys.stdout.flush()


if __name__ == "__main__":
    main()
