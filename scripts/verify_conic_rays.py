"""Replay the small QP and conic displacement panels with exact binary rationals."""

import argparse
import csv
import struct
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "benchmarks" / "results"
SOLVERS = ("before", "after")


def words(field):
    """Read the binary64 solver output without decimal rounding."""
    if field == "NA":
        return ()
    return tuple(
        Fraction(struct.unpack(">d", bytes.fromhex(word))[0])
        for word in field.split(",")
    )


def lorentz(head, *tail):
    return head >= 0 and head * head >= sum(v * v for v in tail)


def displacement(row):
    name = row["case"]
    y = words(row["prices"])
    x = words(row["base"])
    d = words(row["direction"])
    if row["expected"] != row["status"]:
        return False

    if row["status"] == "Infeasible" and not (x or d):
        if name in {"coupled", "diagonal", "offset"}:
            a, b = y
            return a + b == 0 and a + (2 if name == "offset" else -1) * b > 0
        if name in {"opposing", "scaled", "curved"}:
            u, a, v, b = y
            scale = 8 if name == "scaled" else 1
            return (
                lorentz(u, a)
                and lorentz(v, b)
                and a + scale * b == 0
                and 2 * a - u - scale * (v + 2 * b) > 0
            )
    if row["status"] == "Unbounded" and not y:
        if name in {"half_line", "maximize"}:
            (base,), (step,) = x, d
            return lorentz(2 * base - 1, base) and lorentz(2 * step, step) and step > 0
        if name in {"flat", "flat_cone"}:
            a, b = x
            u, v = d
            if u != v or u + v <= 0:  # Qd = 0 and cᵀd < 0
                return False
            if name == "flat":
                return a == b
            return lorentz(a, b - 1) and lorentz(u, v)
    return False


def separation(row):
    """Check all twelve free columns, both simplex prices and four dual cones."""
    h = Fraction(float(row["half_gap"]))
    prices = tuple(Fraction(float(v)) for v in row["prices"].split(","))
    if row["status"] != "Infeasible" or h <= 0 or len(prices) != 16:
        return False
    s, t, u, v = prices[:4]
    if row["frame"] == "Rotated":
        k = Fraction(3, 4)
        u, v = k * u + v, k * v - u
    elif row["frame"] != "Axial":
        return False

    if s + t <= 0:
        return False
    for i, y in enumerate([-3, 1, 1, -5]):
        j = 4 + 3 * i
        block = prices[j : j + 3]
        weight = s if i < 2 else t
        expected = (
            (1 + h) * u - Fraction(y, 2) * v - weight,
            -u,
            -v / 2 if i < 2 else -v,
        )
        if block != expected or not lorentz(*block):
            return False
    return True


def displacement_fixtures():
    cases = {
        "Infeasible": ("coupled", "diagonal", "offset", "opposing", "scaled", "curved"),
        "Unbounded": ("half_line", "maximize", "flat", "flat_cone"),
        "Optimal": ("touching", "bounded"),
    }
    for solver in SOLVERS:
        for status, names in cases.items():
            for case, precision, spacing, cap in product(
                names, ("f32", "f64"), ("1", "64"), ("2", "32", "4096")
            ):
                limited = cap == "2" or (solver == "before" and status != "Optimal")
                yield (solver, case, precision, spacing, cap), (status, limited)


def separation_fixtures():
    for solver, method, frame, h, trial in product(
        SOLVERS,
        ("pdhg", "auto"),
        ("Axial", "Rotated"),
        (0.25, 0.0625, 0.015625, 0.00390625, 0, -0.125),
        range(6),
    ):
        status = "Infeasible" if h > 0 else "Optimal"
        limited = 0 < h < 0.25 and (solver == "before" or method == "pdhg")
        yield (solver, method, frame, str(h), str(trial)), (status, limited)


def separation_limit(row, location):
    cap = 4096
    if (
        int(row["iteration_limit"]) != cap
        or row["check_every"] != "1"
        or row["limit_ms"] != "2000"
        or row["within_budget"] != "true"
    ):
        raise ValueError(f"{location} unexpected separation budget")
    return cap


def replay(path, check, fixtures, *, fields, payload, limit, label=None):
    """Verify every expected solve, allowing only the declared iteration limits."""
    counts = Counter()
    remaining = dict(fixtures)
    with path.open() as handle:
        for index, row in enumerate(csv.DictReader(handle, delimiter="\t"), 2):
            solver = row["solver"]
            counts[solver, "rows"] += 1
            location = f"{path}:{index}"
            cap = limit(row, location)
            key = (solver, *(row[field] for field in fields))
            if key not in remaining:
                raise ValueError(f"{location} duplicate or unknown {key}")
            expected, limited = remaining.pop(key)
            iterations = int(row["iterations"])
            if not 0 <= iterations <= cap or float(row["tolerance"]) != 1e-8:
                raise ValueError(f"{location} invalid limit or tolerance")
            if row["status"] != expected and not (
                limited and row["status"] == "IterationLimit" and iterations == cap
            ):
                raise ValueError(f"{location} unexpected outcome for {key}")
            if label is not None and row[label] != expected:
                raise ValueError(f"{location} wrong fixture label")
            ray = row["status"] in {"Infeasible", "Unbounded"}
            if row["verified_ray"] != str(ray).lower():
                raise ValueError(f"{location} inconsistent status")
            if ray:
                if not check(row):
                    raise ValueError(f"{location} invalid {row['status']} witness")
                counts[solver, "rays"] += 1
            elif any(row[k] != "NA" for k in payload):
                raise ValueError(f"{location} unexpected witness")

    if remaining:
        raise ValueError(f"{path} missing {len(remaining)} solves")
    for solver in SOLVERS:
        total = counts[solver, "rows"]
        print(
            f"{path.name} {solver} verified {counts[solver, 'rays']} rays in {total} solves"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT)
    options = parser.parse_args()
    replay(
        options.results / "displacement.tsv",
        displacement,
        displacement_fixtures(),
        fields=("case", "precision", "check_every", "limit"),
        payload=("prices", "base", "direction"),
        limit=lambda row, _: int(row["limit"]),
        label="expected",
    )
    replay(
        options.results / "ellipsoid-separation.tsv",
        separation,
        separation_fixtures(),
        fields=("method", "frame", "half_gap", "trial"),
        payload=("prices",),
        limit=separation_limit,
    )
