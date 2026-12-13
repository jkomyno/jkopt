# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check how reordering the pinned binary cover affects a short MILP search."""

import argparse
import csv
import random
import sys
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

from compare_roster import jkopt
from run_stress import cases


def shuffled(source, seed):
    # This MPS has one integer block. Keep markers, named coefficients,
    # the objective row, RHS and bounds intact. Move whole columns together.
    lines = source.splitlines(keepends=True)
    cols = lines.index("COLUMNS\n")
    rhs = lines.index("RHS\n")
    if "INTORG" not in lines[cols + 1] or "INTEND" not in lines[rhs - 1]:
        raise ValueError("expected the pinned single integer block")
    rows = lines[lines.index("ROWS\n") + 1 : cols - 1]
    columns = [
        "".join(group)
        for _, group in groupby(lines[cols + 2 : rhs - 1], lambda s: s.split()[0])
    ]
    rng = random.Random(seed)
    rng.shuffle(rows)
    rng.shuffle(columns)
    lines[cols + 2 : rhs - 1] = columns
    lines[lines.index("ROWS\n") + 1 : cols - 1] = rows
    return "".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    args = parser.parse_args()
    [(row, path)] = cases("stress", 3, ["neos-820879"], "milp")
    optimum = float(row["mip_optimum"])
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "seed",
            "build",
            "limit_s",
            "status",
            "objective",
            "bound",
            "gap",
            "solve_s",
            "wall_s",
        ]
    )
    order = [("before", args.before), ("after", args.after)]
    with TemporaryDirectory() as tmp:
        # Seeds 1-8 informed the dive policy. Keep 9-16 separate.
        for seed in range(1, 17):
            model = Path(tmp) / f"permutation-{seed}.mps"
            model.write_text(shuffled(path.read_text(), seed))
            for label, binary in order:
                result = jkopt(model, binary, 1)
                status, cost, bound, gap, *_ = result
                if not (bound <= optimum + 1e-8 and cost >= optimum - 1e-8):
                    raise ValueError((seed, label, result))
                if status == "Optimal" and not (
                    abs(cost - optimum) <= 1e-8 and 0 <= gap <= 1e-8
                ):
                    raise ValueError((seed, label, result))
                out.writerow([seed, label, 1, *result])
                sys.stdout.flush()
            order.reverse()


if __name__ == "__main__":
    main()
