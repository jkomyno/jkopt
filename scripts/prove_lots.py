"""Check the supportcase20 production plan against an uncapacitated lower bound."""

import argparse
import csv
import gzip
import hashlib
import sys
from itertools import accumulate
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / ".cache/benchmarks/transfer/supportcase20.mps.gz"
EXPORT = ROOT / "benchmarks/results/climb/lot-point.tsv"
SETUP = 400


class Model(NamedTuple):
    sense: dict[str, str]
    rows: dict[str, dict[str, int]]
    rhs: dict[str, int]
    binary: set[str]
    upper: dict[str, int]
    columns: set[str]


def number(token):
    value = int(token)
    if abs(value) > 2**53:
        raise ValueError(f"number outside exact binary64 range: {token}")
    return value


def read_model(path):
    """Read the fixed one-entry-per-line layout of the archived minimization MPS."""
    data = path.read_bytes()
    with (ROOT / "benchmarks/transfer.tsv").open() as fp:
        digest = next(
            r["sha256"]
            for r in csv.DictReader(fp, delimiter="\t")
            if r["name"] == "supportcase20"
        )
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("input digest mismatch")

    sense, rows, rhs, upper = {}, {}, {}, {}
    columns, binary, marked = set(), set(), set()
    integer = False
    section = None
    for line in gzip.decompress(data).decode().splitlines():
        if not line.strip() or line.startswith("*"):
            continue
        tokens = line.split()
        if not line[0].isspace():
            section = tokens[0]
        elif section == "ROWS":
            kind, row = tokens
            if row in sense or kind not in {"N", "E", "L", "G"}:
                raise ValueError(row)
            sense[row] = kind
            rows[row] = {}
        elif section == "COLUMNS":
            col, row, val = tokens
            if row == "'MARKER'":
                integer = val == "'INTORG'"
                continue
            if col in rows[row]:
                raise ValueError(f"duplicate coefficient {col}, {row}")
            columns.add(col)
            if integer:
                marked.add(col)
            rows[row][col] = number(val)
        elif section == "RHS":
            _, row, val = tokens
            if row in rhs or sense[row] == "N":
                raise ValueError(row)
            rhs[row] = number(val)
        elif section == "BOUNDS":
            kind, _, col, *value = tokens
            if col in upper or col not in columns:
                raise ValueError(col)
            if kind == "BV" and not value:
                binary.add(col)
                upper[col] = 1
            elif kind == "UP" and len(value) == 1:
                upper[col] = number(value[0])
            else:
                raise ValueError(line)
        else:
            raise ValueError(section)
    if marked != binary or [r for r in sense if sense[r] == "N"] != ["OBJ"]:
        raise ValueError("unexpected integer markers or objective")
    return Model(sense, rows, rhs, binary, upper, columns)


def periods(model):
    """Check all premises for the relaxation without using any reference cost."""
    sense, rows, rhs, binary, _, _ = model
    gates = {}
    for r, terms in rows.items():
        if sense[r] != "L":
            continue
        (y, a), (x, b) = sorted(terms.items(), key=lambda item: item[1])
        if (
            y not in binary
            or x in binary
            or x in gates
            or a >= 0
            or b != 1
            or rhs.get(r, 0)
        ):
            raise ValueError(f"unexpected production gate {r}")
        gates[x] = y
    if len(gates) != len(binary) or set(gates.values()) != binary:
        raise ValueError("production gates must be in bijection with switches")

    fixed, holding, total = "C1(2)", "C798(2)", "C0(1)"
    prefixes = {}
    for r, terms in rows.items():
        if sense[r] != "E" or r in {"c0", "c111", "c222"}:
            continue
        produced = {j for j, v in terms.items() if j in gates and v == 1}
        (stock,) = [j for j, v in terms.items() if v == -1]
        if (
            len(terms) != len(produced) + 1
            or len(produced) in prefixes
            or stock in gates
            or stock in binary
            or stock in {fixed, holding, total}
        ):
            raise ValueError(f"unexpected inventory equation {r}")
        prefixes[len(produced)] = (produced, stock, rhs.get(r, 0))

    previous, seen = set(), set()
    last = 0
    result = []
    for t in range(1, len(gates) + 1):
        produced, stock, quantity = prefixes[t]
        if stock in seen or not previous < produced or quantity < last:
            raise ValueError(
                "prefixes must be nested with distinct stocks and nonnegative demand"
            )
        (x,) = produced - previous
        result.append((quantity - last, gates[x], x, stock))
        previous, last = produced, quantity
        seen.add(stock)

    bills = {
        "c0": {**dict.fromkeys(binary, SETUP), fixed: -1},
        "c111": {**dict.fromkeys(seen, 1), holding: -1},
        "c222": {fixed: 1, holding: 1, total: -1},
    }
    for r, expected in bills.items():
        if sense[r] != "E" or rows[r] != expected or rhs.get(r, 0):
            raise ValueError(f"unexpected prices in {r}")
    if rows["OBJ"] != {total: 1}:
        raise ValueError("unexpected objective")
    return result


def score(model, point):
    if set(point) != model.columns:
        raise ValueError("different variable sets")
    for j, value in point.items():
        if not isinstance(value, int) or value < 0 or value > model.upper.get(j, value):
            raise ValueError(f"invalid bound or integrality at {j}")
    for r, terms in model.rows.items():
        residual = sum(point[j] * v for j, v in terms.items()) - model.rhs.get(r, 0)
        if (model.sense[r] in ("L", "E") and residual > 0) or (
            model.sense[r] in ("G", "E") and residual < 0
        ):
            raise ValueError(f"row violation at {r}")
    return sum(point[j] * v for j, v in model.rows["OBJ"].items())


def intervals(demand, setup):
    """Best prefix costs after dropping both storage and production ceilings."""
    if setup < 0 or any(q < 0 for q in demand):
        raise ValueError("negative demand or price")
    cumulative = list(accumulate(demand, initial=0))
    costs, starts = [0], []
    for end in range(1, len(cumulative)):
        # Given the open periods, each unit comes from the latest open
        # period at or before demand. Moving it later only saves storage.
        carry = 0
        best = None
        for start in range(end - 1, -1, -1):
            lot = cumulative[end] - cumulative[start]
            candidate = (costs[start] + carry + (setup if lot else 0), start)
            best = candidate if best is None else min(best, candidate)
            carry += lot
        cost, start = best
        starts.append(start)
        costs.append(cost)
    return costs[1:], starts


def prove(model, point):
    stages = periods(model)
    cost = score(model, point)
    lower, starts = intervals([row[0] for row in stages], SETUP)
    if cost != lower[-1]:
        raise ValueError(f"plan costs {cost}, lower bound {lower[-1]}")
    for t, ((d, y, x, s), bound, start) in enumerate(
        zip(stages, lower, starts, strict=True), start=1
    ):
        yield (t, d, start + 1, bound, y, point[y], x, point[x], s, point[s])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=MODEL)
    parser.add_argument("--point", type=Path, default=EXPORT)
    args = parser.parse_args()
    model = read_model(args.model)
    point = {}
    with args.point.open() as fp:
        for j, v in csv.reader(fp, delimiter="\t"):
            if j in point:
                raise ValueError(f"duplicate column {j}")
            point[j] = number(v)
    rows = list(prove(model, point))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "period",
            "demand",
            "last_start",
            "lower_bound",
            "switch",
            "active",
            "production",
            "units",
            "stock",
            "held",
        ]
    )
    out.writerows(rows)


if __name__ == "__main__":
    main()
