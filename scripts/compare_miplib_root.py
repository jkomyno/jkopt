# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare early MILP points and bounds with one LP node and one iteration."""

import argparse
import csv
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from check_milp import verify
from compare_miplib import MANIFEST, TOL, audit, maximizes, solve, unpack


def compare(row, before, after):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / f"{row['name']}.mps"
        if not unpack(row, path, 128 << 20):
            raise ValueError(f"input too large: {path.name}")
        sign = -1 if maximizes(path) else 1
        for label, binary in [("before", before), ("after", after)]:
            point = path.with_suffix(f".{label}.tsv")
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
                    "0.25",
                    "--node-limit",
                    "1",
                    "--iteration-limit",
                    "1",
                    "--solution",
                    point,
                ],
                path,
                6,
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
                    )
                ],
            ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--names", nargs="+", required=True)
    args = parser.parse_args()
    with MANIFEST.open() as src:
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
        ]
    )
    for name, row in rows.items():
        if name in selected:
            out.writerows(compare(row, args.before, args.after))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
