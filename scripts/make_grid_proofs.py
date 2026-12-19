"""Compress a JKOPT_DUMP_GRID transcript into one modular witness per model."""

from fractions import Fraction
import json
from math import gcd, lcm
import sys

from grid_certificate import check, forced, require


def derive(eq, target):
    # A node represents a primitive equation and its rational parent multipliers.
    # Delay expansion into the original rows until a divisor improves.
    nodes, useful = [None]*len(eq), []
    divisor = 1

    def eliminate(order, key):
        nonlocal divisor
        basis = {}
        for a, b, node in order:
            while a:
                g = gcd(*a.values())
                if (b*divisor) % g:
                    divisor = lcm(divisor, g // gcd(g, b))
                    useful.append((node, g, b))
                    if divisor == target:
                        return basis
                j = min(a, key=key)
                if j not in basis:
                    basis[j] = a, b, node
                    break
                c, r, parent = basis[j]
                u, v = c[j], -a[j]
                g = gcd(u, v)
                u, v = u // g, v // g
                a = {i: w for i in a.keys() | c.keys()
                     if (w := u*a.get(i, 0) + v*c.get(i, 0))}
                b = u*b + v*r
                h = gcd(b, *a.values()) or 1
                a, b = {i: w//h for i, w in a.items()}, b//h
                nodes.append((node, parent, u, v, h))
                node = len(nodes)-1
        return basis

    rows = [(a, b, i) for i, (a, b) in enumerate(eq)]
    # Start with the objective equation. Exclude it from the pivot basis.
    if target > 1:
        eliminate([rows[-1]], int)
    if divisor != target:
        basis = eliminate(sorted(rows[:-1], key=lambda row: len(row[0])), int)
        if divisor != target:
            eliminate((basis[j] for j in sorted(basis, reverse=True)),
                      lambda j: (j not in basis, -j if j in basis else j))
    require(divisor == target, f"divisor {divisor} short of {target}")
    # Project each useful RHS onto the prime powers not already covered.
    # For two fractions of orders D and E first normalize both to 1/D and
    # 1/E modulo one. Bezout combines them into 1/lcm(D,E).
    work = {}
    d = 1
    for node, g, b in useful:
        frac = Fraction(b, g)
        e = frac.denominator
        m = lcm(d, e)
        s, t = m//d, m//e
        u = pow(s, -1, t)
        v = (1-u*s)//t
        work = {j: val*u for j, val in work.items()}
        work[node] = work.get(node, 0) + Fraction(v*pow(frac.numerator, -1, e), g)
        d = m
    for j in reversed(range(len(eq), len(nodes))):
        val = work.pop(j, 0)
        if val:
            left, right, u, v, h = nodes[j]
            work[left] = work.get(left, 0) + val*u/h
            work[right] = work.get(right, 0) + val*v/h
    modulus = lcm(*(w.denominator for w in work.values()))
    weights = [[i, int(w*modulus) % modulus] for i, w in sorted(work.items()) if w % 1]
    return modulus, weights


def generate(line):
    name, d, e, vectors = line.split(" ", 3)
    x, y = json.loads("[" + vectors.replace("] [", "], [") + "]")
    data = dict(name=name, dx=int(d), dy=int(e), x=x, y=y)
    eq, _ = forced(data)
    data["modulus"], data["weights"] = derive(eq, int(d))
    check(data)
    return data


if __name__ == "__main__":
    for record in sys.stdin:
        if " [" in record:
            print(json.dumps(generate(record), separators=(",", ":")), flush=True)
