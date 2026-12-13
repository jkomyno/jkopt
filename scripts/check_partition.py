"""Check partition proof bounds at several LP budgets against an exact subset DP."""

import argparse
import random
from collections import Counter
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory

from run_stress import measure

ROWS = 13


def instance(seed, path):
    rng = random.Random(seed)
    n = ROWS
    columns = [(1 << i, rng.randint(50, 65)) for i in range(n)]
    for _ in range(144):
        mask = sum(1 << j for j in rng.sample(range(n), rng.randint(2, 5)))
        columns.append((mask, rng.randint(5, 40)))

    @cache
    def optimum(remaining):
        if not remaining:
            return 0
        pivot = remaining & -remaining
        return min(
            cost + optimum(remaining ^ mask)
            for mask, cost in columns
            if mask & pivot and mask & remaining == mask
        )

    # Duplicate equalities to exercise large-partition presolve while keeping
    # the oracle small. A tiny offset bypasses the fixed-point pricing shortcut.
    rows = list(range(n)) * 10
    rng.shuffle(rows)
    sign = 1 if seed % 2 == 0 else -1
    lines = [
        "NAME partition",
        "OBJSENSE",
        " MIN" if sign == 1 else " MAX",
        "ROWS",
        " N obj",
    ]
    lines.extend(f" E r{i}" for i in range(len(rows)))
    lines.append("COLUMNS")
    for j, (mask, cost) in enumerate(columns):
        lines.append(f" x{j} obj {sign * cost}")
        lines.extend(f" x{j} r{i} 1" for i, bit in enumerate(rows) if mask & (1 << bit))
    lines.extend(["RHS", " rhs obj 1e-30"])
    lines.extend(f" rhs r{i} 1" for i in range(len(rows)))
    lines.append("BOUNDS")
    lines.extend(f" BV b x{j}" for j in range(len(columns)))
    path.write_text("\n".join([*lines, "ENDATA", ""]))
    return sign, optimum((1 << n) - 1), columns


def verified_cost(point, columns):
    entries = point.read_text().splitlines()
    values = dict(line.split() for line in entries)
    if len(entries) != len(columns) or len(values) != len(columns):
        raise ValueError("incorrect number of solution entries")
    covered = cost = 0
    for j, (mask, price) in enumerate(columns):
        value = float(values[f"x{j}"])
        if value == 0:
            continue
        if value != 1 or covered & mask:
            raise ValueError(f"invalid cover at x{j}")
        covered |= mask
        cost += price
    if covered != (1 << ROWS) - 1:
        raise ValueError("incomplete partition")
    return cost


def check(binary, seed, directory):
    path, point = directory / "case.mps", directory / "point.tsv"
    sign, optimum, columns = instance(seed, path)
    previous = -float("inf")
    for budget in (1, 9, 19, 2048):
        point.unlink(missing_ok=True)
        fields = measure(
            [
                binary,
                "solve",
                path,
                "--method",
                "milp",
                "--node-limit",
                str(budget),
                "--time-limit",
                "2",
                "--tolerance",
                "1e-8",
                "--solution",
                point,
            ],
            timeout=4,
        )
        status = fields["status"]
        if status not in ("Optimal", "NodeLimit"):
            raise ValueError(fields)
        bound = sign * float(fields["bound"])
        if not previous - 1e-6 <= bound <= optimum + 1e-6:
            raise ValueError((previous, bound, optimum))
        previous = bound
        cost = None
        if "objective" in fields:
            cost = verified_cost(point, columns)
            if cost < optimum or cost != sign * float(fields["objective"]):
                raise ValueError((cost, optimum, fields))
        if status == "Optimal":
            if cost != optimum or abs(bound - optimum) > 1e-6:
                raise ValueError((optimum, fields))
            return budget
    raise ValueError("proof budget exhausted")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seeds", type=int, default=256)
    args = parser.parse_args()
    if args.seeds < 1:
        parser.error("expected a positive seed count")
    proofs = Counter()
    with TemporaryDirectory() as tmp:
        for seed in range(args.seeds):
            try:
                proofs[check(args.binary, seed, Path(tmp))] += 1
            except Exception as exc:
                raise RuntimeError(f"failed on seed {seed}") from exc
    print("LP budget\tnew proofs")
    for budget, count in sorted(proofs.items()):
        print(f"{budget}\t{count}")


if __name__ == "__main__":
    main()
