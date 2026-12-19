"""One-second adaptive recovery, substituting singleton equations in bulk."""

import json
import sys
from fractions import Fraction as F

from bit_recovery import (
    active,
    approximate,
    backsolve,
    clock,
    dual_fit,
    echelon,
    face,
    feasible,
    inputs,
    model,
    pack,
)


def substitute(equations, end):
    fixed = {}
    while True:
        rest = []
        for a, b in equations:
            if clock() > end:
                raise TimeoutError
            row = {}
            for j, t in a.items():
                if j in fixed:
                    b -= t * fixed[j]
                elif t:
                    row[j] = t
            if len(row) == 1:
                j, t = next(iter(row.items()))
                fixed[j] = F(b, t)
            elif row:
                if isinstance(b, F):
                    row = {j: t * b.denominator for j, t in row.items()}
                    b = b.numerator
                rest.append((row, b))
            elif b:
                raise ValueError("inconsistent point")
        if len(rest) == len(equations):
            break
        equations = rest
    basis = echelon(rest, end)
    for j, t in fixed.items():
        basis[j] = ({j: t.denominator}, t.numerator)
    return basis


def propose(problem, x, y, e, raw, end):
    def prices():
        if e:
            yield y, e
        else:
            for cap in (1000, 1000000):
                yield pack(approximate(raw, cap))
        yield dual_fit(problem, x, raw, end)

    for yy, ee in prices():
        if clock() > end:
            return
        constraints = face(problem, yy, ee)
        if constraints is None:
            continue
        for tol in (None, 1e-7, 0):
            if clock() > end:
                return
            try:
                basis = (
                    {}
                    if tol is None
                    else substitute(list(active(constraints, x, tol)), end)
                )
            except (TimeoutError, ValueError):
                continue
            for cap in (1000, 1000000, 100000000):
                if clock() > end:
                    return
                seed = [0 if j in basis else value for j, value in enumerate(x)]
                z, d = pack(backsolve(basis, approximate(seed, cap)))
                if feasible(constraints, z, d):
                    return {"x": z, "dx": d, "y": yy, "dy": ee}, (
                        "rat" if tol is None else "active" if tol else "face"
                    )


if __name__ == "__main__":
    print("name\tstatus\tdx_bits\tdy_bits\tms")
    with open(sys.argv[1], "x") as out:
        for name, x, y, e, raw in inputs(sys.stdin):
            model_data = model(name)
            start = clock()
            try:
                result = propose(model_data, x, y, e, raw, start + 1)
            except (TimeoutError, ValueError):
                result = None
            elapsed = clock() - start
            if result and elapsed <= 1:
                p, status = result
                print(
                    json.dumps(dict(p, name=name), separators=(",", ":")),
                    file=out,
                    flush=True,
                )
                print(
                    name,
                    status,
                    p["dx"].bit_length(),
                    p["dy"].bit_length(),
                    round(elapsed * 1000, 3),
                    sep="\t",
                    flush=True,
                )
            else:
                print(
                    name, "miss", 0, 0, round(elapsed * 1000, 3), sep="\t", flush=True
                )
