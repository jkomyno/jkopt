"""Audit the archived Nidda points and prove a bound for integral switches."""

import argparse
import csv
import gzip
import hashlib
import sys
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

NAME = "neos-3754480-nidda"
MODEL = Path(__file__).resolve().parents[1] / f".cache/benchmarks/miplib/{NAME}.mps.gz"
MODEL_HASH = "63f322dd9be49acf31f7579d8f04e3bb578bdd7ca7d3525683384190c9a8bf7f"
POINT_HASH = (
    "2895198d8c8e5dcf7bce475ef0bfad02691d7284e531c44c862bd57e585f3ee3",
    "86f31d1e3aa8bcc8f28968f34f40cb37ee62a203bca7780939e57843b60108d6",
    "6ca8c393c6220293009644ec7b1c048ce6c8513d6dfb2968e0c2bafd7670f02a",
)
N = 50
LIMIT = 10000
K = 20
REFERENCE = Q("12939.7540104743")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verified(data, expected):
    require(hashlib.sha256(data).hexdigest() == expected, "input hash mismatch")
    return data


def column(name):
    require(name.startswith("C") and 1 <= int(name[1:]) <= 253, "unknown column")
    return int(name[1:]) - 1


@dataclass
class Model:
    costs: list
    rows: list
    rhs: list

    def audit(self, point):
        require(len(point) == 253, "wrong point length")
        bits = point[203:]
        integrality = max(abs(v - round(v)) for v in bits)
        bound = max(0, -min(point), max(bits) - 1)
        excess = []
        for i, row in enumerate(self.rows):
            diff = sum(point[j] * a for j, a in row.items()) - self.rhs[i]
            excess.append(-diff if 2 <= i < 102 else diff)
        violation = max(bound, max(excess))
        cost = sum(a * x for a, x in zip(self.costs, point, strict=True))
        return cost, integrality, violation, excess.index(max(excess)) + 1

    def validate(self):
        require(self.costs[2:103] == [K] + [1] * 100, "unexpected tail cost")
        require(
            all(j >= 203 for row in self.rows[:2] for j in row), "not binary budgets"
        )
        for i in range(N):
            b = i + 203
            for axis in (0, 1):
                z = i + 103 + axis * N
                start = 102 + i + axis * 3 * N
                for r, row, rhs in (
                    (start, {axis: 1, z: -1, b: LIMIT}, LIMIT),
                    (start + N, {axis: -1, z: 1}, 0),
                    (start + 2 * N, {z: 1, b: -LIMIT}, 0),
                ):
                    require(
                        self.rows[r] == row and self.rhs[r] == rhs,
                        "missing product row",
                    )
            for r in (2 + i, 2 + i + N):
                row = self.rows[r]
                support = {0, 1, 2, r + 1, 103 + i, 153 + i, b}
                require(
                    set(row) <= support and row[2] == row[r + 1] == 1, "bad loss row"
                )

    def losses(self, i, bit):
        for r in (2 + i, 2 + i + N):
            a = self.rows[r]
            yield (
                self.rhs[r] - a.get(203 + i, 0) * bit,
                -a.get(0, 0) - a.get(103 + i, 0) * bit,
                -a.get(1, 0) - a.get(153 + i, 0) * bit,
            )

    def products(self, bits, u, v):
        require(len(bits) == N and set(bits) <= {0, 1}, "nonbinary assignment")
        x = (
            [u, v]
            + [Q(0)] * 101
            + [z * bit for z in (u, v) for bit in bits]
            + list(bits)
        )
        residuals = [
            self.rhs[i] - sum(x[j] * a for j, a in self.rows[i].items())
            for i in range(2, 102)
        ]
        x[2] = max(Q(0), sorted(residuals, reverse=True)[K])
        for j, r in enumerate(residuals, 3):
            x[j] = max(Q(0), r - x[2])
        return x


def model(binary):
    """Read only the pinned MPS layout, keeping decimals or rounding each once."""
    data = gzip.decompress(verified(MODEL.read_bytes(), MODEL_HASH))
    number = (lambda text: Q(float(text))) if binary else Q
    rows, senses = [], []
    rhs = [Q(0)] * 402
    integers, bounded = set(), set()
    marker = False
    for line in data.decode().splitlines():
        if line[0] != " ":
            section = line.split()[0]
            continue
        parts = line.split()
        if section == "ROWS":
            require(parts[1] == f"R{len(rows) + 1:04}", "unexpected row order")
            senses.append(parts[0])
            rows.append({})
        elif section == "COLUMNS":
            name, key, value = parts
            if key == "'MARKER'":
                marker = value == "'INTORG'"
                continue
            j = column(name)
            if marker:
                integers.add(j)
            row = rows[int(key[1:]) - 1]
            require(j not in row, "duplicate coefficient")
            row[j] = number(value)
        elif section == "RHS":
            _, key, value = parts
            rhs[int(key[1:]) - 1] = number(value)
        elif section == "BOUNDS":
            kind, _, name, value = parts
            require(kind == "UP" and number(value) == 1, "unexpected bound")
            bounded.add(column(name))
        else:
            raise ValueError(section)
    require(integers == bounded == set(range(203, 253)), "unexpected binary columns")
    require(
        "".join(senses) == "LL" + "G" * 100 + "L" * 300 + "N", "unexpected row senses"
    )
    objective = rows.pop()
    p = Model([objective.get(j, Q(0)) for j in range(253)], rows, rhs)
    p.validate()
    return p


def published(archive):
    with ZipFile(archive) as source:
        for i, checksum in enumerate(POINT_HASH, 1):
            data = gzip.decompress(source.read(f"solutions/{NAME}/{i}/{NAME}.sol.gz"))
            x = [Q(0)] * 253
            for line in verified(data, checksum).decode().splitlines():
                if line.startswith("C"):
                    name, value = line.split()
                    x[column(name)] = Q(value)
            yield x


def active(p, bits, u, v):
    """For each switch, take the larger of its two losses and zero."""
    result = []
    for i, bit in enumerate(bits):
        planes = [*p.losses(i, bit), (Q(0), Q(0), Q(0))]
        value, plane = max((c + a * u + b * v, (c, a, b)) for c, a, b in planes)
        result.append((value, i, plane))
    return sorted(result, reverse=True)


def fixed(p, hint):
    """At v=0, intersect the marginal losses and balance their slopes."""
    bits = [round(x) for x in hint[203:]]
    near = active(p, bits, hint[0], 0)
    _, i, (c, a, _) = near[K - 1]
    _, j, (e, b, _) = near[K]
    require(a != b, "parallel price supports")
    u = (e - c) / (a - b)
    ranks = active(p, bits, u, 0)
    require(
        ranks[K - 1][0] == ranks[K][0] > 0
        and {r[1] for r in ranks[K - 1 : K + 1]} == {i, j},
        "wrong marginal losses",
    )
    weights = [Q(0)] * N
    for _, k, _ in ranks[: K - 1]:
        weights[k] = Q(1)
    slope = p.costs[0] + sum(t * p.costs[103 + k] for k, t in enumerate(bits))
    slope += sum(r[2][1] for r in ranks[: K - 1])
    weights[i] = -(slope + b) / (a - b)
    weights[j] = 1 - weights[i]
    require(
        min(weights) >= 0 and max(weights) <= 1 and sum(weights) == K,
        "invalid loss weights",
    )

    point = p.products(bits, u, 0)
    cost, integer, violation, _ = p.audit(point)
    require(integer == violation == 0, "infeasible reconstructed point")
    lower = [sum(t * p.costs[203 + k] for k, t in enumerate(bits))]
    for axis in (0, 1):
        lower.append(
            p.costs[axis]
            + sum(t * p.costs[103 + axis * N + k] for k, t in enumerate(bits))
        )
    for _, k, line in ranks:
        for index, value in enumerate(line):
            lower[index] += weights[k] * value
    require(
        lower[0] == cost and lower[1] == 0 and lower[2] >= 0,
        "unsupported fixed optimum",
    )
    return point, weights


def report(solutions):
    points = list(published(solutions))
    for mode in ("decimal", "binary64"):
        p = model(mode == "binary64")
        optimum, _ = fixed(p, points[1])
        for number, x in enumerate(points, 1):
            bits = list(map(round, x[203:]))
            require(bits == optimum[203:], "archive rounds to a different assignment")
            for kind, y in (
                ("printed", x),
                ("rounded", x[:203] + bits),
                ("rebuilt", p.products(bits, *x[:2])),
            ):
                cost, integer, violation, row = p.audit(y)
                yield (
                    mode,
                    number,
                    kind,
                    float(cost),
                    float(cost - REFERENCE),
                    float(integer),
                    float(violation),
                    row if violation else "-",
                    str(cost),
                )
        cost, _, _, _ = p.audit(optimum)
        yield (
            mode,
            "-",
            "fixed",
            float(cost),
            float(cost - REFERENCE),
            0,
            0,
            "-",
            str(cost),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--solutions", type=Path, required=True, help="published solutions.zip"
    )
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "coefficients",
            "point",
            "trial",
            "cost",
            "difference",
            "integrality",
            "violation",
            "row",
            "exact",
        ]
    )
    writer.writerows(report(args.solutions))


if __name__ == "__main__":
    main()
