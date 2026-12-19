"""Check primal, dual and minimum common denominator using integer arithmetic.

Parser scope is the hash-checked linear MPS files in the grid experiment.
No optimization code or floating-point operations are used by check().
"""

from collections import defaultdict
import csv
from fractions import Fraction
import gzip
import hashlib
import json
from math import gcd
from pathlib import Path

PROOFS = Path("benchmarks/results/grid-proofs.jsonl")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def model(name):
    for group in ("unseen", "transfer", "difficult", "holdout", "stress"):
        with open(f"benchmarks/{group}.tsv") as stream:
            meta = next((r for r in csv.DictReader(stream, delimiter="\t")
                         if r["name"] == name), None)
        if meta:
            break
    require(meta is not None, "unknown model")
    raw_mps = group == "stress"
    path = Path(".cache/benchmarks", group, name + (".mps" if raw_mps else ".mps.gz"))
    raw = path.read_bytes()
    key = "mps_sha256" if raw_mps else "sha256"
    require(hashlib.sha256(raw).hexdigest() == meta[key], "input checksum")
    return parse((raw if raw_mps else gzip.decompress(raw)).decode("ascii"))


def integer(text):
    n = Fraction(text)
    require(n.denominator == 1, "nonintegral data")
    return n.numerator


def parse(text):
    rows, kinds, columns, rhs, ranges, boxes = {}, {}, {}, {}, {}, {}
    marked = set()
    in_integer = False
    section = None
    for line in text.splitlines():
        if not line.strip() or line.startswith("*"):
            continue
        t = line.split()
        if not line.startswith(" "):
            section = t[0]
            require(section in ("NAME", "OBJSENSE", "ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "ENDATA"),
                    "unsupported MPS section")
        elif section == "OBJSENSE":
            require(t == ["MIN"], "unsupported sense")
        elif section == "ROWS":
            kind, key = t
            require(key not in rows and kind in ("L", "G", "E", "N"), "invalid row")
            kinds[key] = kind
            rows[key] = defaultdict(int)
        elif section == "COLUMNS":
            if t[1] == "'MARKER'":
                require(t[2] in ("'INTORG'", "'INTEND'"), "bad marker")
                in_integer = t[2] == "'INTORG'"
                continue
            j = columns.setdefault(t[0], len(columns))
            if in_integer:
                marked.add(j)
            for key, value in zip(t[1::2], t[2::2], strict=True):
                rows[key][j] += integer(value)
        elif section in ("RHS", "RANGES"):
            table = rhs if section == "RHS" else ranges
            for key, value in zip(t[1::2], t[2::2], strict=True):
                require(key not in table and key in rows, "invalid RHS or range")
                table[key] = integer(value)
        elif section == "BOUNDS":
            kind, j = t[0], columns[t[2]]
            value = integer(t[3]) if len(t) == 4 else None
            lo, hi = boxes.get(j, (0, None))
            if kind == "UP":
                hi = value
                if hi < 0 and j not in boxes:
                    lo = None
            elif kind in ("LI", "LO"):
                lo = value
            elif kind == "PL":
                hi = None
            elif kind == "FX":
                lo = hi = value
            elif kind == "FR":
                lo = hi = None
            elif kind == "BV":
                lo, hi = 0, 1
            else:
                raise ValueError(kind)
            boxes[j] = lo, hi
        else:
            raise ValueError(section)
    obj, *free = [k for k in rows if kinds[k] == "N"]
    for key in free:
        del rows[key]
    c = rows.pop(obj)
    constraints = []
    for key, a in rows.items():
        kind, b, delta = kinds[key], rhs.get(key, 0), ranges.get(key)
        lo, hi = (None if kind == "L" else b), (None if kind == "G" else b)
        if delta is not None:
            if kind == "L" or (kind == "E" and delta < 0):
                lo = b - abs(delta)
            else:
                hi = b + abs(delta)
        constraints.append((dict(a), lo, hi))
    bounds = [boxes.get(j, (0, 1 if j in marked else None)) for j in range(len(columns))]
    return dict(c), -rhs.get(obj, 0), constraints, bounds


def forced(data):
    c, offset, rows, bounds = model(data["name"])
    d, e, x, y = (data[k] for k in ("dx", "dy", "x", "y"))
    require(len(x) == len(bounds) and len(y) == len(rows), "witness length")
    require(all(type(v) is int for v in [d, e] + x + y) and min(d, e) > 0, "integer data")
    red = [e*c.get(j, 0) for j in range(len(bounds))]
    for (a, _, _), v in zip(rows, y):
        for j, t in a.items():
            red[j] -= t*v
    dual = e*offset
    equations = []
    stacked = rows + [({j: 1}, l, u) for j, (l, u) in enumerate(bounds)]
    for (a, lo, hi), price in zip(stacked, y+red, strict=True):
        ax = sum(t*x[j] for j, t in a.items())
        require(lo is None or d*lo <= ax, "lower violation")
        require(hi is None or ax <= d*hi, "upper violation")
        if price or (lo is not None and lo == hi):
            b = lo if price >= 0 else hi
            require(b is not None and ax == b*d, "invalid support")
            dual += b*price
            equations.append((a, b))
    linear = sum(t*x[j] for j, t in c.items())
    require((linear+d*offset)*e == dual*d, "objective gap")
    # The objective equality is forced too. Divide out common factors.
    g = gcd(linear, d)
    equations.append(({j: t*(d//g) for j, t in c.items()}, linear//g))
    return equations, linear + d*offset


def check(data):
    eq, cost = forced(data)
    m, d = data["modulus"], data["dx"]
    require(type(m) is int and m > 0 and m % d == 0, "invalid modulus")
    sums, rhs = defaultdict(int), 0
    for i, weight in data["weights"]:
        require(type(i) is int and 0 <= i < len(eq) and type(weight) is int, "bad term")
        a, b = eq[i]
        for j, value in a.items():
            sums[j] += weight*value
        rhs += weight*b
    require(all(v % m == 0 for v in sums.values()), "fractional column")
    require(m // gcd(m, rhs) == d, "insufficient divisor")
    return Fraction(cost, d)


if __name__ == "__main__":
    with PROOFS.open() as stream:
        proofs = [json.loads(line) for line in stream]
    expected = set()
    for path in Path("benchmarks/results").glob("denominator-*-forward.tsv"):
        with path.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["status"] == "ok" and row["face_divisor"] in (row["dx"], row["grid"]):
                    expected.add((row["name"], int(row["face_divisor"])))
    require(expected and len(expected) == len(proofs)
            and expected == {(p["name"], p["dx"]) for p in proofs}, "incomplete proof set")
    for proof in proofs:
        print(proof["name"], check(proof), proof["dx"], len(proof["weights"]))
