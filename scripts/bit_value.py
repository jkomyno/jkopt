"""Independent objective denominator cap from the integral constraint matrix."""

import json
import sys
from fractions import Fraction as F

from bit_cost import dual_bound
from bit_recovery import feasible
from grid_certificate import model, require


def cap_bits(rows, n):
    # Upper-bound the squared Hadamard product by a power of two.
    # Appending I handles all boxes, including lineality completion.
    squares = [1] * n
    for a, _, _ in rows:
        for j, t in a.items():
            squares[j] += t * t
    return (1 + sum((t - 1).bit_length() for t in squares)) // 2


def check(p):
    problem = model(p["name"])
    c, offset, rows, boxes = problem
    x, d = p["x"], p["dx"]
    require(
        feasible(rows, x, d)
        and feasible([({j: 1}, l, u) for j, (l, u) in enumerate(boxes)], x, d),
        "infeasible",
    )
    cost = F(sum(t * x[j] for j, t in c.items()), d) + offset
    bits = cap_bits(rows, len(x))
    for k in (8, 16, 32, 64, 128, 256):
        bound = dual_bound(problem, p["y"], p["dy"], k)
        if bound is None:
            continue
        require(bound <= cost, "bad lower bound")
        if (cost - bound) * (cost.denominator << bits) < 1:
            return bits, k, int(bound == cost)
    return bits, 0, 0


if __name__ == "__main__":
    print("name\tcap_bits\tcertified_k\tequal")
    for p in map(json.loads, sys.stdin):
        print(p["name"], *check(p), sep="\t")
