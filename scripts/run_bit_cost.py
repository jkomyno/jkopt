"""Measure checked postprocessing separately from LP solve and reconstruction."""

import json
import sys
from fractions import Fraction as F
from statistics import median

from bit_cost import (
    compile_rows,
    crt_dot,
    dual_bound,
    encoding,
    frontier,
    isolate,
    replay,
)
from bit_moves import candidates
from bit_recovery import clock, face
from grid_certificate import model, require


def run(p, out):
    name = p["name"]
    problem = model(name)
    c, offset, _, _ = problem
    d, e = p["dx"], p["dy"]
    upper = F(sum(t * p["x"][j] for j, t in c.items()), d) + offset
    exact = isolated = finite = 0
    for k in (8, 16, 32, 64, 128, 256):
        lo = dual_bound(problem, p["y"], e, k)
        if lo is None:
            continue
        require(lo <= upper, "invalid lower bound")
        finite = finite or k
        if lo == upper:
            exact = exact or k
        # Diagnostic only. The already checked primal scale supplies the cap.
        if isolate(lo, upper, d) == upper:
            isolated = isolated or k
        if exact:
            break
    rows = face(problem, p["y"], e)
    dual_bytes = encoding(p["y"], e, False)[1]
    records = []
    start = clock()

    def variants():
        yield "original", p, 0, 0
        yield from candidates(problem, p, start + 2)

    for mode, q, changed, frob in variants():
        elapsed = (clock() - start) * 1000
        if mode != "original" and elapsed > 2000:
            break
        x, m = q["x"], q["dx"]
        odd = m // (m & -m)
        if mode == "original":
            # Validate the widest raw dot via a separate modular route.
            a = max(rows, key=lambda r: sum(abs(t * x[j]) for j, t in r[0].items()))[0]
            require(
                crt_dot(a, x) == sum(t * x[j] for j, t in a.items()), "CRT mismatch"
            )
        for local in (False, True):
            t = clock()
            parts, size = encoding(x, m, local)
            plan, peak, ops, wide = compile_rows(rows, parts, m, local)
            prep = (clock() - t) * 1000
            samples = []
            for _ in range(3):
                t = clock()
                require(replay(plan), "infeasible candidate")
                samples.append(1000 * (clock() - t))
            nnz = sum(v != 0 for v in x)
            vector = (size + dual_bytes, peak, ops, wide, nnz)
            records.append(
                (
                    mode,
                    local,
                    vector,
                    (
                        changed,
                        frob,
                        m.bit_length(),
                        m.bit_count(),
                        odd.bit_length(),
                        finite,
                        isolated,
                        exact,
                        round(elapsed, 3),
                        round(prep, 3),
                        round(median(samples), 3),
                    ),
                    q,
                )
            )
    ids = frontier([r[2] for r in records])
    best = min(ids, key=lambda i: records[i][2])
    for i, (mode, local, vector, stats, _) in enumerate(records):
        print(
            name,
            mode,
            int(local),
            *vector,
            *stats,
            int(i in ids),
            int(i == best),
            sep="\t",
            flush=True,
        )
    print(json.dumps(records[best][-1], separators=(",", ":")), file=out, flush=True)


if __name__ == "__main__":
    print(
        "name\tmode\tlocal\tbytes\trow_bits\tproducts\twide_rows\tnnz\tchanged\tfrob2\td_bits\tpopcount\todd_bits\tfinite_k\tisolate_k\texact_k\tcumulative_ms\tprep_ms\treplay_ms\tpareto\tselected"
    )
    with open(sys.argv[1], "x") as out:
        for record in map(json.loads, sys.stdin):
            run(record, out)
