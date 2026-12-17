"""Generate max-min allocations with independently enumerated optima."""

import csv
import gzip
import random
from hashlib import sha256
from itertools import product
from pathlib import Path


def instance(seed, people, count, contested):
    rng = random.Random(seed)
    values = [[rng.randrange(1, 10) for _ in range(count)] for _ in range(people)]
    if contested:
        for row in values:
            row[0] = 30

    optimum = 0
    for owners in product(range(people), repeat=count):
        scores = [0] * people
        for item, owner in enumerate(owners):
            scores[owner] += values[owner][item]
        optimum = max(optimum, min(scores))

    # Minimize -Z, with one column for each recipient-item pair.
    lines = ["NAME          allocation", "ROWS", " N  COST"]
    lines.extend(f" G  P{i}" for i in range(people))
    lines.extend(f" E  I{j}" for j in range(count))
    lines.extend(["COLUMNS", "    Z  COST  -1"])
    lines.extend(f"    Z  P{i}  -1" for i in range(people))
    names = []
    for i, row in enumerate(values):
        for j, value in enumerate(row):
            name = f"X{i}_{j}"
            lines.append(f"    {name}  P{i}  {value}  I{j}  1")
            names.append(name)
    lines.append("RHS")
    lines.extend(f"    B  I{j}  1" for j in range(count))
    lines.append("BOUNDS")
    lines.extend(f" BV B  {name}" for name in names)
    lines.append("ENDATA")
    return gzip.compress(("\n".join(lines) + "\n").encode("ascii"), mtime=0), -optimum


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1] / ".cache"
    directory = root / "benchmarks" / "allocations"
    directory.mkdir(parents=True, exist_ok=True)
    with (root / "allocations.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["name", "status", "objective", "sha256", "development"])
        for people, count in [(3, 10), (4, 8)]:
            for family in ("independent", "contested"):
                for seed in range(100, 104):
                    name = f"{family}-{people}-{count}-{seed}"
                    data, cost = instance(seed, people, count, family == "contested")
                    (directory / f"{name}.mps.gz").write_bytes(data)
                    writer.writerow([name, "opt", cost, sha256(data).hexdigest(), 0])
