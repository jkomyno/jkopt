"""Variable-denominator MILP control. Only the primal upper bound is replayed."""

import json
import sys

import highspy as hp
from grid_certificate import forced, require
from run_slabs import BUDGET, clock, cohort, face, objective_scale, setup, solve


def direct(p, rows, boxes, g):
    start = clock()
    n = len(boxes)
    # z and k are integral, d=g*k. Keep zero bounds as column bounds.
    matrix = []

    def add(a, l, u):
        if l == u:
            matrix.append(({**a, n: -g * l}, 0, 0))
        else:
            if l is not None:
                matrix.append(({**a, n: -g * l}, 0, None))
            if u is not None:
                matrix.append(({**a, n: -g * u}, None, 0))

    for a, l, u in rows:
        add(a, l, u)
    bounds = []
    for j, (l, u) in enumerate(boxes):
        if l == u == 0:
            bounds.append((0, 0))
            continue
        bounds.append((0 if l == 0 else None, 0 if u == 0 else None))
        if l or u:
            add({j: 1}, l or None, u or None)
    h = setup(matrix, bounds + [(1, p["dx"] // g)], 1, True)
    h.changeColCost(n, 1.0)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    d = 0
    if solve(h, start + BUDGET):
        *x, k = map(round, h.getSolution().col_value)
        try:
            forced(dict(p, x=x, dx=g * k))
            d = g * k
        except ValueError:
            pass
    elapsed = clock() - start
    if d == g and elapsed <= BUDGET:
        print(json.dumps(dict(p, x=x, dx=d), separators=(",", ":")), file=sys.stderr)
    print(
        p["name"],
        d if elapsed <= BUDGET else 0,
        int(
            h.getModelStatus() == hp.HighsModelStatus.kOptimal
            and elapsed <= BUDGET
            and d > 0
        ),
        round(elapsed * 1000, 2),
        sep="\t",
        flush=True,
    )


if __name__ == "__main__":
    expected = dict(cohort())
    print("name\treplayed_dx\tnumeric_optimal\ttotal_ms")
    for record in sorted(
        (r for r in sys.stdin if " [" in r), reverse="--reverse" in sys.argv
    ):
        name, d, e, v = record.split(" ", 3)
        if name not in expected:
            continue
        dx, _ = expected.pop(name)
        require(dx == int(d), "seed drift")
        x, y = json.loads("[" + v.replace("] [", "], [") + "]")
        p = {"name": name, "x": x, "y": y, "dx": dx, "dy": int(e)}
        eq, rows, boxes = face(p)
        direct(p, rows, boxes, objective_scale(eq))
    require(not expected, str(expected))
