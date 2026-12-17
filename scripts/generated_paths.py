"""Generate switch-controlled timing networks and enumerate their exact optima."""

import csv
import gzip
import random
from hashlib import sha256
from pathlib import Path

import numpy as np


def instance(seed, branches, switches):
    rng = random.Random(seed)
    n = 6 * switches
    caps = [rng.randint(6, 18) for _ in range(n)]
    arcs = []
    for u in range(n - 1):
        v = rng.randrange(u + 1, min(n, u + 6)) if branches else u + 1
        arcs.append((u, v, rng.randrange(switches), rng.randint(1, 4)))

    # Given the switches, the largest feasible times propagate forward
    # in topological order. Negative times exclude that entire assignment.
    masks = np.arange(1 << switches, dtype=np.int32)
    upper = np.broadcast_to(
        np.array(caps, dtype=np.int32)[:, None], (n, len(masks))
    ).copy()
    for u, v, k, delay in arcs:
        upper[v] = np.minimum(upper[v], upper[u] - delay + 5 * ((masks >> k) & 1))
    feasible = masks[upper.min(axis=0) >= 0]
    optimum = int(np.bitwise_count(feasible).min())

    lines = ["NAME          timing", "ROWS", " N  COST", " E  COUNT"]
    columns = {f"T{i}": [] for i in range(n)}
    for k in range(switches):
        columns[f"S{k}"] = [("COUNT", -1)]
    for u, v, k, delay in arcs:
        row = f"R{u}"
        lines.append(f" L  {row}")
        columns[f"T{u}"].append((row, -1))
        columns[f"T{v}"].append((row, 1))
        columns[f"S{k}"].append((row, -5))
    columns["Z"] = [("COST", 1), ("COUNT", 1)]
    lines.append("COLUMNS")
    for name, entries in columns.items():
        lines.extend(f"    {name}  {row}  {value}" for row, value in entries)
    lines.append("RHS")
    lines.extend(f"    B  R{u}  {-delay}" for u, _, _, delay in arcs)
    lines.extend(["BOUNDS", " FR B  Z"])
    lines.extend(f" UP B  T{i}  {cap}" for i, cap in enumerate(caps))
    lines.extend(f" BV B  S{k}" for k in range(switches))
    lines.append("ENDATA")
    return gzip.compress(("\n".join(lines) + "\n").encode("ascii"), mtime=0), optimum


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1] / ".cache"
    directory = root / "benchmarks" / "timing"
    directory.mkdir(parents=True, exist_ok=True)
    with (root / "timing.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["name", "status", "objective", "sha256", "development"])
        for size in (12, 16):
            for family in ("chain", "tree"):
                for seed in (*range(4), *range(100, 104)):
                    name = f"{family}-{size}-{seed}"
                    data, cost = instance(seed, family == "tree", size)
                    (directory / f"{name}.mps.gz").write_bytes(data)
                    writer.writerow(
                        [name, "opt", cost, sha256(data).hexdigest(), int(seed < 100)]
                    )
