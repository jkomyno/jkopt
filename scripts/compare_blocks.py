# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Time verified proofs on deterministic integer blocks with shared resources."""

import argparse
import csv
import random
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from compare_roster import highs, jkopt


def generate(path, count, links):
    """Each block can select up to two items, with a local weight limit."""
    rng = random.Random(1000 * links + count)
    limits = {f"R{i}": count * 2 for i in range(links)}
    columns = []
    for k in range(count):
        limits[f"L{k}"] = 7
        limits[f"N{k}"] = 2
        for j in range(5):
            rows = {f"L{k}": rng.randint(1, 6), f"N{k}": 1}
            rows.update((f"R{i}", rng.randint(1, 4)) for i in range(links))
            rows["OBJ"] = -rng.randint(1, 99)
            columns.append((f"X{k}_{j}", rows))
    rng.shuffle(columns)
    lines = ["NAME BLOCKS", "ROWS", " N OBJ", *(f" L {r}" for r in limits), "COLUMNS"]
    for name, rows in columns:
        lines.extend(f"    {name}  {r}  {a}" for r, a in rows.items())
    lines.append("RHS")
    lines.extend(f"    RHS1  {r}  {v}" for r, v in limits.items())
    lines.append("BOUNDS")
    lines.extend(f" BV BND1  {name}" for name, _ in columns)
    path.write_text("\n".join([*lines, "ENDATA", ""]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--trials", type=int, default=3)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "blocks",
            "links",
            "trial",
            "solver",
            "status",
            "objective",
            "bound",
            "gap",
            "solve_s",
            "wall_s",
        ]
    )
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "blocks.mps"
        for links, sizes in enumerate([[8, 32, 64], [8, 16, 32], [4, 8, 12]], 1):
            for count in sizes:
                generate(path, count, links)
                status, opt, *_ = highs(path, 5)
                if status != "Optimal":
                    raise ValueError((count, links, status))
                builds = [("before", args.before), ("after", args.after)]
                for trial in range(args.trials):
                    for label, binary in builds:
                        result = jkopt(path, binary.resolve(), 0.25)
                        if (
                            (result[0] == "Optimal" and abs(result[1] - opt) > 1e-7)
                            or result[2] > opt + 1e-7
                            or result[1] < opt - 1e-7
                        ):
                            raise ValueError((count, links, label, opt, result))
                        out.writerow([count, links, trial + 1, label, *result])
                    builds.reverse()


if __name__ == "__main__":
    main()
