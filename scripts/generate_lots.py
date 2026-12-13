"""Generate and check the production lot-sizing MILPs in benchmarks/lots.tsv."""

import csv
from hashlib import sha256
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache" / "benchmarks" / "lots"
STORAGE = 32


class Period(NamedTuple):
    demand: int
    capacity: int
    setup: int
    unit: int
    holding: int


def periods(horizon: int) -> list[Period]:
    return [
        Period(
            demand=6 + 7 * t % 11,
            capacity=22 + 5 * t % 9,
            setup=39 + 13 * t % 19,
            unit=4 + 3 * t % 7,
            holding=1 + t % 2,
        )
        for t in range(horizon)
    ]


def optimum(plan: list[Period]) -> int:
    # With setup decisions fixed, an integral min-cost flow optimum exists.
    costs = {0: 0}
    for p in plan:
        after = {}
        for stock, previous in costs.items():
            minimum = max(0, stock - p.demand)
            maximum = min(STORAGE, stock + p.capacity - p.demand)
            for left in range(minimum, maximum + 1):
                made = left + p.demand - stock
                cost = previous + p.unit * made + p.holding * left
                if made:
                    cost += p.setup
                if left not in after or cost < after[left]:
                    after[left] = cost
        costs = after
    return costs[0]


def mps(name: str, plan: list[Period]) -> bytes:
    lines = [f"NAME          {name}", "ROWS", " N  COST"]
    for t in range(len(plan)):
        lines.extend([f" E  D{t}", f" L  CAP{t}"])
    lines.append("COLUMNS")
    bounds = ["BOUNDS"]
    for t, p in enumerate(plan):
        lines.extend(
            [
                f"    X{t}  COST  {p.unit}",
                f"    X{t}  D{t}  1  CAP{t}  1",
                f"    Y{t}  COST  {p.setup}  CAP{t}  {-p.capacity}",
            ]
        )
        bounds.extend([f" LO B  X{t}  0", f" UP B  X{t}  {p.capacity}", f" BV B  Y{t}"])
        if t + 1 < len(plan):
            lines.extend(
                [f"    S{t}  COST  {p.holding}", f"    S{t}  D{t}  -1  D{t + 1}  1"]
            )
            bounds.extend([f" LO B  S{t}  0", f" UP B  S{t}  {STORAGE}"])
    lines.append("RHS")
    lines.extend(f"    B  D{t}  {p.demand}" for t, p in enumerate(plan))
    return ("\n".join([*lines, *bounds, "ENDATA"]) + "\n").encode("ascii")


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    with (ROOT / "benchmarks" / "lots.tsv").open(newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            name = row["name"]
            plan = periods(int(name.removeprefix("lots-")))
            data = mps(name, plan)
            if sha256(data).hexdigest() != row["mps_sha256"]:
                raise ValueError(f"{name} MPS checksum mismatch")
            if optimum(plan) != int(row["mip_optimum"]):
                raise ValueError(f"{name} objective mismatch")
            path = CACHE / f"{name}.mps"
            path.write_bytes(data)
            print(path)


if __name__ == "__main__":
    main()
