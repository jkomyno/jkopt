"""Reconstruct and check rational feasible schedules against the original decimal CBF."""

import argparse
import csv
import gzip
import hashlib
import sys
from fractions import Fraction as Q
from pathlib import Path

import cbf

DATA = Path("benchmarks/results/climb/commitment-points")
DEFAULT_CASES = (
    "50_0_1_w", "50_0_2_w", "50_0_3_w", "50_0_4_w", "50_0_5_w",
    "100_0_1_w", "100_0_3_w", "100_0_4_w", "100_0_5_w",
)


def blocks(cones):
    start = 0
    for kind, count in cones:
        yield kind, range(start, start + count)
        start += count


def check(values, cones):
    """Check every cone without normalizing or rounding residuals."""
    if len(values) != sum(count for _, count in cones):
        raise ValueError("wrong number of coordinates")
    for kind, indices in blocks(cones):
        if kind == "F":
            continue
        if kind == "QR":
            a, b, *tail = (values[j] for j in indices)
            if min(a, b) < 0 or 2 * a * b < sum(t * t for t in tail):
                raise ValueError(f"violated rotated cone at {indices.start}")
        elif kind in ("L+", "L-", "L="):
            for j in indices:
                v = values[j]
                if (kind == "L+" and v < 0 or kind == "L-" and v > 0
                        or kind == "L=" and v != 0):
                    raise ValueError(f"violated {kind} constraint at {j}")
        else:
            raise ValueError(f"unexpected cone {kind}")


def verify(model, integers, x):
    if model.sense != "MIN" or len(x) != model.n:
        raise ValueError("expected a full point for a minimization")
    if any(x[j].denominator != 1 for j in integers):
        raise ValueError("fractional integer variable")
    check(x, model.var_cones)
    activity = [Q()] * model.m
    for i, b in model.b:
        activity[i] += b
    for i, j, a in model.a:
        activity[i] += a * x[j]
    check(activity, model.con_cones)
    return sum((c * x[j] for j, c in model.c), Q(model.c0))


def dot(row, x):
    return sum((a * x[j] for j, a in row.items()), Q())


def eliminate(candidates, x):
    """Pivot short ramp rows first. Leave nonpivot production at its submitted value."""
    basis = {}
    for _, row, rhs in sorted(candidates, key=lambda eq: (len(eq[1]), eq[0])):
        while row:
            j = min(row)
            pivot = row.pop(j)
            if j not in basis:
                basis[j] = ({k: a / pivot for k, a in row.items()}, rhs / pivot)
                break
            previous, value = basis[j]
            rhs -= pivot * value
            for k, a in previous.items():
                row[k] = row.get(k, Q()) - pivot * a
                if row[k] == 0:
                    del row[k]
    # Dependent proposals can disagree. Only verify() decides feasibility.
    for j in sorted(basis, reverse=True):
        row, rhs = basis[j]
        x[j] = rhs - dot(row, x)


def repair(model, integers, submitted):
    """Keep switches, rebuild startup costs and correct small production discrepancies."""
    if len(submitted) != model.n:
        raise ValueError("incomplete point")
    x = submitted.copy()
    rows = [{} for _ in range(model.m)]
    offsets = [Q()] * model.m
    for i, b in model.b:
        offsets[i] += b
    for i, j, a in model.a:
        rows[i][j] = rows[i].get(j, Q()) + a

    directions = [None] * model.m
    quadratic = {}
    gates = set(integers)
    for kind, indices in blocks(model.con_cones):
        if kind == "QR":
            columns = []
            for i in indices:
                (term,) = rows[i].items()
                j, coefficient = term
                if coefficient != 1 or offsets[i] != 0:
                    raise ValueError("unexpected quadratic term")
                columns.append(j)
            gate, epigraph, flow = columns
            if gate not in gates or gate in quadratic:
                raise ValueError("expected a distinct integer switch for each cone")
            quadratic[gate] = (epigraph, flow)
        elif kind in cbf.LINEAR:
            for i in indices:
                directions[i] = kind
        else:
            raise ValueError("unsupported constraint")
    flows = {flow for _, flow in quadratic.values()}
    charges = {j for j, c in model.c if c == 1 and j not in gates and j not in flows}
    if quadratic.keys() != gates or len(charges) != len(gates):
        raise ValueError("unexpected switch or startup layout")
    for j in charges:
        x[j] = Q()
    for i, row in enumerate(rows):
        active = charges.intersection(row)
        if active:
            (j,) = active
            if directions[i] != "L+" or row[j] != 1:
                raise ValueError("unexpected startup row")
            x[j] = max(x[j], -offsets[i] - sum(a * x[k] for k, a in row.items() if k != j))

    # Near-binding rows suggest a basis. This threshold never enters the exact check.
    near = Q(1, 10**8)
    candidates = []
    for kind, indices in blocks(model.var_cones):
        if kind == "L+":
            for j in indices:
                if j in flows and abs(x[j]) < near:
                    candidates.append((0, {j: Q(1)}, Q()))
    for i, row in enumerate(rows):
        if directions[i] not in ("L=", "L+", "L-"):
            continue
        coefficients = {j: a for j, a in row.items() if j in flows and a}
        if not coefficients:
            continue
        rhs = -offsets[i] - sum(a * x[j] for j, a in row.items() if j not in flows)
        if directions[i] == "L=" or abs(dot(coefficients, x) - rhs) < near:
            candidates.append((int(directions[i] != "L="), coefficients, rhs))
    eliminate(candidates, x)
    for gate, (epigraph, flow) in quadratic.items():
        if x[gate] not in (0, 1) or x[gate] == 0 and x[flow] != 0:
            raise ValueError("invalid switched flow")
        x[epigraph] = x[flow] ** 2 / 2
    if any(x[j] != submitted[j] for j in gates):
        raise ValueError("changed switch")
    return x


def replay(case, args):
    name = case["name"]
    data = (Path(".cache/benchmarks/misocp") / (case["cblib"] + ".cbf.gz")).read_bytes()
    if hashlib.sha256(data).hexdigest() != case["sha256"]:
        raise ValueError(f"{name} archive checksum mismatch")
    model, ids = cbf.read_mixed(gzip.decompress(data).decode(), number=Q)
    if args.replay:
        exact = (args.replay / f"{name}.exact").read_text()
        x = list(map(Q, exact.split()))
        move = None
    else:
        source = args.points / f"{name}.point"
        if source.exists():
            text = source.read_text()
        else:
            text = gzip.decompress(source.with_suffix(".point.gz").read_bytes()).decode()
        # The first number in a benchmark export is elapsed time.
        original = [Q(float(v)) for v in text.split()[1:]]
        x = repair(model, ids, original)
        move = float(max(abs(a - b) for a, b in zip(x, original, strict=True)))
    value = verify(model, ids, x)
    if args.emit:
        args.emit.mkdir(parents=True, exist_ok=True)
        (args.emit / f"{name}.exact").write_text("\n".join(map(str, x)) + "\n")
    reference = Q(case["copt_objective"])
    return dict(name=name, columns=model.n, rows=model.m, integers=len(ids), max_move=move,
                cost_exact=value, cost=float(value), reference=case["copt_objective"],
                difference=float(value - reference), below_reference=int(value < reference))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--points", type=Path, default=DATA, help="directory of .point or .point.gz files")
    source.add_argument("--replay", type=Path, help="check exact points without any repair")
    parser.add_argument("--emit", type=Path, help="write the checked rational coordinates")
    parser.add_argument("--case", choices=(*DEFAULT_CASES, "100_0_2_w"), action="append")
    args = parser.parse_args()
    with Path("benchmarks/misocp.tsv").open() as f:
        manifest = {c["name"]: c for c in csv.DictReader(f, delimiter="\t")}
    rows = [replay(manifest[name], args) for name in args.case or DEFAULT_CASES]
    writer = csv.DictWriter(sys.stdout, rows[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
