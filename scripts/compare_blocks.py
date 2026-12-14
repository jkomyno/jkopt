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

from compare_miplib import HIGHS, solve, worker
from compare_roster import jkopt


def generate(path, count, links, offset):
    """Each block can select up to two items, with a local weight limit."""
    rng = random.Random(offset + 1000 * links + count)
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
    write_model(path, rng, columns, limits)


def cycles(path, count, links, offset):
    """Pack nonadjacent vertices on odd cycles under shared bonus budgets."""
    rng = random.Random(offset + 2000 * links + count)
    limits = {f"R{i}": count // (links + 1) for i in range(links)}
    columns = []
    for k in range(count):
        length = 5 + 2 * (k % 2)
        for j in range(length):
            edge = f"E{k}_{j}"
            limits[edge] = 1
            rows = {edge: 1, f"E{k}_{(j + 1) % length}": 1, "OBJ": -10}
            if j < links:
                rows[f"R{j}"] = 1
                rows["OBJ"] -= 1
            columns.append((f"X{k}_{j}", rows))
    write_model(path, rng, columns, limits)


def cycle_optimum(count, links):
    """Exact negative reward for an even number of alternating 5- and 7-cycles."""
    bonus = links * (count // (links + 1))
    # Every maximum independent set meets the first three vertices.
    # Without a bonus vertex a cycle loses exactly one selection when
    # all three positions are budgeted. Use one bonus per distinct cycle.
    lost = count - bonus if links == 3 else 0
    return -(10 * (5 * (count // 2) - lost) + bonus)


def write_model(path, rng, columns, limits):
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
    parser.add_argument("--trials", type=int, default=6)
    parser.add_argument(
        "--seed-offset",
        type=int,
        default=0,
        help="change packing data and both column permutations",
    )
    parser.add_argument(
        "--retry",
        action="store_true",
        help="rerun the two 32-cycle timeouts with five seconds per solve",
    )
    args = parser.parse_args()
    seconds = 5.0 if args.retry else 0.25
    nodes = 1_000_000_000 if args.retry else 100_000
    if args.trials < 1:
        parser.error("expected positive trial count")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "family",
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
        cases = [
            ("packing", links, count)
            for links, sizes in enumerate([[8, 32, 64], [8, 16, 32], [4, 8, 12]], 1)
            for count in sizes
        ]
        cases.extend(
            ("cycles", links, count)
            for links in range(1, 4)
            for count in [8, 16, 20, 24, 32]
        )
        if args.retry:
            cases = [("cycles", links, 32) for links in (1, 2)]
        for family, links, count in cases:
            (cycles if family == "cycles" else generate)(
                path, count, links, args.seed_offset
            )
            builds = [("before", args.before), ("after", args.after), (HIGHS, None)]
            optimum = cycle_optimum(count, links) if family == "cycles" else None
            for trial in range(args.trials):
                results = []
                for label, binary in builds:
                    if binary is None:
                        run = solve(worker("highs", path, str(seconds)), path, 10.0)
                        if run["status"] != "Optimal":
                            raise ValueError((family, count, links, run))
                        result = (
                            run["status"],
                            float(run["objective"]),
                            float(run["bound"]),
                            (float(run["objective"]) - float(run["bound"]))
                            / max(1.0, abs(float(run["objective"]))),
                            run["solve_s"],
                            run["wall_s"],
                        )
                        if optimum is None:
                            optimum = result[1]
                    else:
                        result = jkopt(path, binary.resolve(), seconds, nodes=nodes)
                    results.append((label, result))
                for label, result in results:
                    if (
                        (result[0] == "Optimal" and abs(result[1] - optimum) > 1e-7)
                        or result[2] > optimum + 1e-7
                        or result[1] < optimum - 1e-7
                    ):
                        raise ValueError((count, links, label, optimum, result))
                    out.writerow([family, count, links, trial + 1, label, *result])
                builds.append(builds.pop(0))


if __name__ == "__main__":
    main()
