"""Audit scaled MILPs by enumerating signed integers and solving the remaining interval exactly."""

import argparse
import csv
import itertools
import math
import random
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

EPS = Fraction(1, 10**8)
DOMAINS = [(-2, 3), (0, 4), (0, 1), (-3, 4)]


def instance(seed):
    rng = random.Random(seed)
    witness = [rng.randint(lo, h) for lo, h in DOMAINS]
    objective = [rng.randint(-8, 8) for _ in witness]
    rows = []
    for i in range(6):
        weights = [rng.randint(-8, 8) for _ in witness]
        if i < 2:
            weights[-1] = 0
            weights[0] *= 12
            weights[1] *= 12
            weights[2] = rng.choice([-1, 1])
        rhs = sum(a * x for a, x in zip(weights, witness)) + rng.randrange(5)
        rows.append((weights, rhs))
    return objective, rows


def intervals(rows, margin=0):
    for values in itertools.product(*(range(lo, hi + 1) for lo, hi in DOMAINS[:-1])):
        lo, hi = DOMAINS[-1]
        lo -= margin
        hi += margin
        for weights, rhs in rows:
            left = rhs - sum(a * v for a, v in zip(weights, values))
            a = weights[-1]
            if a > 0:
                hi = min(hi, Fraction(left, a))
            elif a < 0:
                lo = max(lo, Fraction(left, a))
            elif left < 0:
                break
            if lo > hi:
                break
        else:
            yield values, lo, hi


def optimum(cost, rows):
    return min(
        sum(c * v for c, v in zip(cost, values)) + min(cost[-1] * lo, cost[-1] * hi)
        for values, lo, hi in intervals(rows)
    )


def representable(cost, rows, best, power):
    """Can any binary64 point satisfy even the tolerance-expanded optimal face?"""
    relaxed = [
        (a, rhs + EPS / (2**power if i % 2 else 1)) for i, (a, rhs) in enumerate(rows)
    ]
    gap = EPS * max(1, abs(best))
    relaxed.append((cost, best + gap))
    relaxed.append(([-c for c in cost], -best + gap))
    for _, lo, hi in intervals(relaxed, EPS):
        y = float(lo)
        if y < lo:
            y = math.nextafter(y, math.inf)
        if y <= hi:
            return True
    return False


def mps(cost, rows, power):
    scales = [2.0 ** (power if i % 2 else -power) for i in range(len(rows))]
    lines = [
        "NAME mixed",
        "ROWS",
        " N obj",
        *[f" L r{i}" for i in range(len(rows))],
        "COLUMNS",
    ]
    for j, c in enumerate(cost):
        lines.append(f" x{j} obj {c}")
        for i, (a, _) in enumerate(rows):
            lines.append(f" x{j} r{i} {a[j] * scales[i]}")
    lines.append("RHS")
    lines.extend(f" b r{i} {rhs * scales[i]}" for i, (_, rhs) in enumerate(rows))
    lines.append("BOUNDS")
    for j, (lo, h) in enumerate(DOMAINS):
        lower, upper = ("LI", "UI") if j < 3 else ("LO", "UP")
        lines.extend([f" {lower} b x{j} {lo}", f" {upper} b x{j} {h}"])
    return "\n".join([*lines, "ENDATA", ""])


def check(point, fields, cost, rows, best, power):
    if fields["status"] == "NumericalError" and not representable(
        cost, rows, best, power
    ):
        return "unrepresentable"
    if fields["status"] != "Optimal":
        return (
            "wrong" if fields["status"] in ("Infeasible", "Unbounded") else "unresolved"
        )
    values = {
        k: Fraction(float(v)) for k, v in map(str.split, point.read_text().splitlines())
    }
    x = [values[f"x{j}"] for j in range(4)]
    if any(v.denominator != 1 for v in x[:3]) or any(
        v < lo - EPS or v > h + EPS for v, (lo, h) in zip(x, DOMAINS)
    ):
        return "domain"
    if any(
        (sum(w * v for w, v in zip(a, x)) - rhs) * (2**power if i % 2 else 1) > EPS
        for i, (a, rhs) in enumerate(rows)
    ):
        return "row"
    obj = sum(c * v for c, v in zip(cost, x))
    if max(
        abs(obj - best),
        abs(Fraction(float(fields["objective"])) - obj),
        abs(Fraction(float(fields["best bound"])) - best),
    ) > EPS * max(1, abs(best)):
        return "objective"
    return "verified"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seeds", type=int, default=100)
    args = parser.parse_args()
    if args.seeds < 1:
        parser.error("--seeds must be positive")
    failed = False
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["seed", "power", "optimum", "status", "outcome"])
    with tempfile.TemporaryDirectory() as tmp:
        model = Path(tmp) / "mixed.mps"
        point = Path(tmp) / "point.tsv"
        for seed in range(args.seeds):
            cost, rows = instance(seed)
            best = optimum(cost, rows)
            for power in (0, 15, 50):
                model.write_text(mps(cost, rows, power))
                point.unlink(missing_ok=True)
                p = subprocess.run(
                    [
                        args.binary.resolve(),
                        "solve",
                        model,
                        "--method",
                        "milp",
                        "--tolerance",
                        "1e-8",
                        "--node-limit",
                        "2048",
                        "--time-limit",
                        "1",
                        "--solution",
                        point,
                    ],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=4,
                )
                fields = dict(line.rsplit(maxsplit=1) for line in p.stdout.splitlines())
                if "status" not in fields:
                    raise RuntimeError(p.stderr or p.stdout)
                outcome = check(point, fields, cost, rows, best, power)
                failed |= outcome not in ("verified", "unrepresentable")
                writer.writerow([seed, power, best, fields["status"], outcome])
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
