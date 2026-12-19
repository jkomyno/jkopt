"""Experimental reconstruction of independently checkable LP pairs from jkopt floats."""

import json
import math
import sys
import time
from fractions import Fraction as F

from grid_certificate import model, require

clock = time.monotonic


def pack(values):
    scale = math.lcm(*(v.denominator for v in values))
    return [v.numerator * (scale // v.denominator) for v in values], scale


def approximate(values, cap):
    return [
        round(v) if abs(v - round(v)) <= 1.0e-8 else F(v).limit_denominator(cap)
        for v in values
    ]


def face(problem, y, e):
    c, _, rows, boxes = problem
    require(len(y) == len(rows) and e > 0, "invalid prices")
    red = [e * c.get(j, 0) for j in range(len(boxes))]
    for (a, _, _), v in zip(rows, y):
        if v:
            for j, t in a.items():
                red[j] -= v * t
    constraints = []
    for i, price in enumerate(y + red):
        if i < len(rows):
            a, l, u = rows[i]
        else:
            j = i - len(rows)
            a = {j: 1}
            l, u = boxes[j]
        if price:
            b = l if price > 0 else u
            if b is None:
                return None
            l = u = b
        constraints.append((a, l, u))
    return constraints


def feasible(constraints, x, d):
    for a, l, u in constraints:
        v = sum(t * x[j] for j, t in a.items())
        if (l is not None and v < l * d) or (u is not None and v > u * d):
            return False
    return True


def echelon(eqs, end, limit=350000):
    """Fraction-free elimination, with sparse unit pivots and work guards."""
    basis = {}
    for a, b in sorted(eqs, key=lambda row: len(row[0])):
        if clock() > end:
            raise TimeoutError
        a = {j: v for j, v in a.items() if v}
        while a:
            limit -= len(a)
            if limit < 0 or len(a) > 4096:
                raise TimeoutError
            # Reuse an existing pivot, then choose the least costly remaining pivot.
            k = next((j for j in a if j in basis), None)
            if k is None:
                k = min(a, key=lambda j: (abs(a[j]), j))
                basis[k] = a, b
                break
            c, r = basis[k]
            g = math.gcd(c[k], a[k])
            u, v = c[k] // g, a[k] // g
            a = {
                j: w
                for j in a.keys() | c.keys()
                if (w := u * a.get(j, 0) - v * c.get(j, 0))
            }
            b = u * b - v * r
            h = math.gcd(b, *a.values()) or 1
            if h != 1:
                a = {j: w // h for j, w in a.items()}
                b //= h
            if b.bit_length() > 512 or any(w.bit_length() > 512 for w in a.values()):
                raise TimeoutError
        if not a and b:
            raise ValueError("inconsistent active set")
    return basis


def backsolve(basis, free):
    x = free.copy()
    for k, (a, b) in reversed(basis.items()):
        x[k] = F(b - sum(v * x[j] for j, v in a.items() if j != k), a[k])
        if x[k].denominator.bit_length() > 1024:
            raise TimeoutError
    return x


def active(constraints, guess, tol):
    for a, l, u in constraints:
        if l == u and l is not None:
            yield a, l
        elif tol:
            value = sum(t * guess[j] for j, t in a.items())
            for b in (l, u):
                if b is not None and abs(value - b) < tol:
                    yield a, b
                    break


def dual_fit(problem, x, y, end):
    c, _, rows, boxes = problem
    eq = [{} for _ in boxes]
    for i, (a, l, u) in enumerate(rows):
        if abs(y[i]) > 1e-8:
            for j, v in a.items():
                eq[j][i] = v
    # A non-bound column needs zero reduced cost.
    equations = [
        (a, c.get(j, 0))
        for j, a in enumerate(eq)
        if all(b is None or abs(x[j] - b) > 1e-7 for b in boxes[j])
    ]
    basis = echelon(equations, end)
    return pack(backsolve(basis, approximate(y, 10000)))


def recover(problem, guess, y, e, raw, mode, end):
    require(len(guess) == len(problem[-1]) and len(raw) == len(problem[-2]), "shape")

    def prices():
        if e:
            yield y, e
        if mode == "fit":
            yield dual_fit(problem, guess, raw, end)
        if not e:
            for cap in (1000, 1000000):
                yield pack(approximate(raw, cap))

    for yy, ee in prices():
        if clock() > end:
            return
        constraints = face(problem, yy, ee)
        if constraints is None:
            continue
        for tol in [None] if mode == "rat" else [1e-7, 0]:
            if clock() > end:
                return
            try:
                basis = (
                    {} if tol is None else echelon(active(constraints, guess, tol), end)
                )
            except ValueError:
                continue
            for cap in (1000, 1000000, 100000000):
                if clock() > end:
                    return
                x, d = pack(backsolve(basis, approximate(guess, cap)))
                if feasible(constraints, x, d):
                    return {"x": x, "dx": d, "y": yy, "dy": ee}


def inputs(stream):
    for line in stream:
        if " [" not in line:
            continue
        name, e, v = line.split(" ", 2)
        guess, y, raw = json.loads("[" + v.replace("] [", "], [") + "]")
        yield name, guess, y, int(e), raw


if __name__ == "__main__":
    print("name\tmode\tstatus\tdx_bits\tdy_bits\tms", flush=True)
    with open(sys.argv[1], "x") as out:
        for name, guess, y, e, raw in inputs(sys.stdin):
            problem = model(name)
            winner = None
            for mode in ("rat", "active", "fit"):
                start = clock()
                status = "miss"
                try:
                    p = recover(problem, guess, y, e, raw, mode, start + 1)
                except (TimeoutError, ValueError) as err:
                    p = None
                    status = type(err).__name__
                elapsed = clock() - start
                if elapsed > 1:
                    status = "late"
                    p = None
                if p:
                    winner = winner or p
                    status = "ok"
                print(
                    name,
                    mode,
                    status,
                    p["dx"].bit_length() if p else 0,
                    p["dy"].bit_length() if p else 0,
                    round(elapsed * 1000, 3),
                    sep="\t",
                    flush=True,
                )
            if winner:
                print(
                    json.dumps(dict(winner, name=name), separators=(",", ":")),
                    file=out,
                    flush=True,
                )
