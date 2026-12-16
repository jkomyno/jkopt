"""Verify the five-row contradiction in the pinned osun model by exact enumeration."""

import gzip
import hashlib
from fractions import Fraction
from itertools import product
from pathlib import Path

MODEL = (
    Path(__file__).resolve().parents[1]
    / ".cache/benchmarks/unseen/neos-3135526-osun.mps.gz"
)
SHA256 = "0449ea6c6aab6a509dcdbe94c75ec2b046a625c7db3c9a24d5e9497c3d8801c2"
ROWS = ("R1408", "R1409", "R1437", "R1438", "R1457")


def minimum_separation(text, number):
    rows, rest = text.split("COLUMNS\n")
    columns, rest = rest.split("RHS\n")
    sides, bounds = rest.split("BOUNDS\n")
    senses = {s[1]: s[0] for line in rows.splitlines() if len(s := line.split()) == 2}
    assert [senses[r] for r in ROWS] == list("GGLLE")
    integer = set()
    inside = False
    terms = {r: {} for r in ROWS}
    for line in columns.splitlines():
        col, row, value = line.split()
        if row == "'MARKER'":
            inside = value == "'INTORG'"
        elif row in terms:
            if inside:
                integer.add(col)
            assert col not in terms[row]
            terms[row][col] = number(value)
    for row in terms.values():
        pivot = row.pop("C0001")
        assert pivot == 1
    switches = sorted(set().union(*terms.values()))
    assert len(switches) == 14 and set(switches) <= integer
    limits = set()
    for tokens in map(str.split, bounds.splitlines()):
        if len(tokens) > 2 and tokens[2] in switches:
            assert tokens[0] == "UP" and tokens[3] == "1"
        limits.add(tuple(tokens))
    assert all(("UP", "BOUND", j, "1") in limits for j in switches)
    assert ("UP", "BOUND", "C0001", "0") in limits
    rhs = {r: number(v) for _, r, v in map(str.split, sides.splitlines()) if r in terms}

    def separation(bits):
        active = [j for j, b in zip(switches, bits, strict=True) if b]
        lo1, lo2, hi1, hi2, fixed = (
            rhs.get(r, 0) - sum(terms[r].get(j, 0) for j in active) for r in ROWS
        )
        return max(lo1, lo2, fixed) - min(hi1, hi2, fixed, 0)

    return min(map(separation, product((0, 1), repeat=len(switches))))


if __name__ == "__main__":
    data = MODEL.read_bytes()
    assert hashlib.sha256(data).hexdigest() == SHA256
    for label, parse in (
        ("decimal", Fraction),
        ("binary64", lambda v: Fraction(float(v))),
    ):
        gap = minimum_separation(gzip.decompress(data).decode(), parse)
        assert gap > 0
        print(label, gap, float(gap))
