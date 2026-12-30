# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Audit an integral periodic difference model and its exact optimum.

The checker retains the original vertices and individual rows. HiGHS
suggests splits, LP multipliers and infeasibility rays. Every terminal
claim is checked by integer addition against the current row bounds.
With --replay, HiGHS only reads the MPS file. No LP is solved.
"""

import argparse
import hashlib
import io
from pathlib import Path
from typing import NamedTuple

import highspy as h
import numpy as np


class Arc(NamedTuple):
    i: int
    j: int
    low: int
    high: int
    lap: int


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integer(v):
    require(v == round(v), "nonintegral data")
    return int(v)


def read(path, point):
    source = h.Highs()
    source.silent()
    require(
        source.readModel(str(path)) == h.HighsStatus.kOk, "invalid or truncated MPS"
    )
    source.ensureRowwise()
    require(source.getModel().hessian_.dim_ == 0, "nonlinear objective")
    p = source.getLp()
    require(
        all(
            t in (h.HighsVarType.kInteger, h.HighsVarType.kContinuous)
            for t in p.integrality_
        ),
        "unsupported domains",
    )
    require(p.sense_ == h.ObjSense.kMinimize and p.offset_ == 0, "unexpected objective")
    values = {}
    for line in point.read_text().splitlines():
        name, v = line.split()
        require(name not in values, "duplicate witness entry")
        values[name] = int(v)
    require(set(p.col_names_) == set(values), "different variables")
    x = [values[j] for j in p.col_names_]
    require(
        all(l <= t <= u for l, t, u in zip(p.col_lower_, x, p.col_upper_, strict=True)),
        "infeasible bounds",
    )
    cost = [integer(v) for v in p.col_cost_]
    target = sum(a * b for a, b in zip(cost, x, strict=True))
    vertices = [
        j for j, t in enumerate(p.integrality_) if t == h.HighsVarType.kContinuous
    ]
    index = {j: i for i, j in enumerate(vertices)}
    period = None
    rows = {}
    a = p.a_matrix_
    offsets, columns, coefficients = a.start_, a.index_, a.value_
    for r in range(p.num_row_):
        bounds = p.row_lower_[r], p.row_upper_[r]
        terms = {
            columns[k]: integer(coefficients[k])
            for k in range(offsets[r], offsets[r + 1])
        }
        require(len(terms) == offsets[r + 1] - offsets[r], "duplicate row term")
        v = sum(x[j] * w for j, w in terms.items())
        require(bounds[0] <= v <= bounds[1], "infeasible witness")
        (lap,) = [j for j in terms if j not in index]
        step = terms.pop(lap)
        period = period or step
        require(
            step == period and 2 <= step <= 1000 and sorted(terms.values()) == [-1, 1],
            "unexpected row",
        )
        i, j = sorted(terms, key=terms.get)
        key = index[i], index[j], lap
        low, high = rows.get(key, (-np.inf, np.inf))
        rows[key] = max(low, bounds[0]), min(high, bounds[1])
    arcs = [Arc(i, j, integer(l), integer(u), k) for (i, j, k), (l, u) in rows.items()]
    require(
        len({e.lap for e in arcs}) == len(arcs) == len(cost) - len(index),
        "laps must be private",
    )
    gradient = [cost[j] for j in vertices]
    divergence = [0] * len(index)
    for i, j, l, u, k in arcs:
        require(
            0 <= u - l < period and max(abs(l), abs(u)) <= 10000, "unsupported interval"
        )
        divergence[i] -= cost[k]
        divergence[j] += cost[k]
    require(
        divergence == [c * period for c in gradient],
        "lap shifts would change the objective",
    )
    return target, arcs, period, gradient, cost


def unwrap(arcs, period, n, cost):
    # Shift each potential by an integral number of periods so that
    # every tree lap becomes zero. This preserves all arc lengths and
    # costs. Relax absolute variable bounds and all other lap bounds.
    require(1 <= n <= 1000, "unsafe distance range")
    d = np.full((n, n), 10**10, dtype=np.int64)
    np.fill_diagonal(d, 0)
    component = list(range(n))
    fixed = {}
    for e in sorted(arcs, key=lambda e: e.high - e.low):
        a, b = component[e.i], component[e.j]
        if a != b:
            component = [a if t == b else t for t in component]
            fixed[e] = 0
            d[e.i, e.j] = e.high
            d[e.j, e.i] = -e.low
    require(len(set(component)) == 1, "disconnected graph")
    while True:
        for i in range(n):
            np.minimum(d, d[:, i, None] + d[None, i, :], out=d)
        require(d.diagonal().min() == 0, "contradictory differences")
        changed = False
        for e in arcs:
            i, j, l, u, _ = e
            first = -((int(d[i, j]) - l) // period)
            last = (u + int(d[j, i])) // period
            require(first <= last, "empty interval")
            if first == last:
                fixed[e] = first
            if u - first * period < d[i, j] or last * period - l < d[j, i]:
                d[i, j] = min(d[i, j], u - first * period)
                d[j, i] = min(d[j, i], last * period - l)
                changed = True
        if not changed:
            break
    require(all(cost[e.lap] == 0 or e in fixed for e in arcs), "ambiguous priced lap")
    offset = sum(cost[e.lap] * k for e, k in fixed.items())
    lo = [-int(d[e.j, e.i]) for e in arcs]
    hi = [int(d[e.i, e.j]) for e in arcs]
    order = sorted(
        (r for r, e in enumerate(arcs) if e not in fixed), key=lambda r: hi[r] - lo[r]
    )
    return lo, hi, order, offset


def audit(rows, arcs, lo, hi, weights, goal):
    require(len(rows) == len(arcs), "incomplete multiplier vector")
    total = 0
    gradient = [0] * len(weights)
    for r, k in enumerate(rows):
        if k:
            require(type(k) is int, "nonintegral multiplier")
            gradient[arcs[r].i] -= k
            gradient[arcs[r].j] += k
            total += k * (lo[r] if k > 0 else hi[r])
    require(gradient == weights and total >= goal, "invalid integer LP certificate")


def decode(lines, size):
    """Preorder splits, or changes from the preceding bound or ray."""
    last = {"B": [0] * size, "R": [0] * size}
    for line in lines:
        words = line.split()
        require(words, "blank proof step")
        kind, *changes = words
        if kind == "S":
            require(len(changes) == 2, "invalid split step")
            yield kind, tuple(map(int, changes))
            continue
        require(kind in last, "unknown proof step")
        row = last[kind]
        previous = -1
        for change in changes:
            index, value = map(int, change.split(":"))
            require(previous < index < size, "invalid multiplier index")
            row[index] = value
            previous = index
        yield kind, row


def encode(stream, previous, kind, step):
    if kind == "S":
        print(kind, *step, file=stream)
        return
    old = previous[kind]
    print(kind, *(f"{j}:{v}" for j, v in enumerate(step) if v != old[j]), file=stream)
    previous[kind] = step


def suggest(solver, arcs, period, order, lo, hi, cutoff):
    solver.run()
    status = solver.getModelStatus()
    if status == h.HighsModelStatus.kInfeasible:
        _, ok, y = solver.getDualRay()
        require(ok, "no ray")
        return "R", [round(v) for v in y]
    require(status == h.HighsModelStatus.kOptimal, "incomplete LP")
    sol = solver.getSolution()
    if solver.getObjectiveValue() >= cutoff - 0.1:
        return "B", [round(v) for v in sol.row_dual]
    x = [round(v) for v in sol.col_value]
    for r in order:
        i, j, l, u, _ = arcs[r]
        delta = x[j] - x[i]
        q = (delta - l) // period
        left = u + period * q
        right = l + period * (q + 1)
        if lo[r] <= left < delta < right <= hi[r]:
            return "S", (r, q)
    raise ValueError("unclosed feasible leaf")


def prove(target, arcs, period, gradient, cost, *, replay=None, record=None):
    n = len(gradient)
    lo, hi, order, offset = unwrap(arcs, period, n, cost)
    require(replay is None or record is None, "cannot record during replay")
    steps = decode(replay, len(arcs)) if replay is not None else None
    solver = None
    if steps is None:
        solver = h.Highs()
        solver.silent()
        solver.setOptionValue("threads", 1)
        solver.setOptionValue("presolve", "off")
        solver.setOptionValue("solver", "simplex")
        for c in gradient:
            solver.addCol(c, -h.kHighsInf, h.kHighsInf, 0, [], [])
        for r, e in enumerate(arcs):
            solver.addRow(lo[r], hi[r], 2, [e.i, e.j], [-1.0, 1.0])
    nodes = duals = rays = 0
    if record is not None:
        previous = {"B": [0] * len(arcs), "R": [0] * len(arcs)}

    def narrow(r, a, b):
        lo[r], hi[r] = a, b
        if solver is not None:
            solver.changeRowBounds(r, a, b)

    def visit():
        nonlocal nodes, duals, rays
        nodes += 1
        if steps is None:
            kind, step = suggest(solver, arcs, period, order, lo, hi, target - offset)
        else:
            entry = next(steps, None)
            require(entry is not None, "truncated proof")
            kind, step = entry
        if record is not None:
            encode(record, previous, kind, step)
        if kind == "R":
            audit(step, arcs, lo, hi, [0] * n, 1)
            rays += 1
        elif kind == "B":
            audit(step, arcs, lo, hi, gradient, target - offset)
            duals += 1
        else:
            r, q = step
            require(0 <= r < len(arcs), "invalid split row")
            # The input arc determines both endpoints. Since every lap
            # is integral, both children together cover all feasible values.
            a, b = lo[r], hi[r]
            left = arcs[r].high + period * q
            right = arcs[r].low + period * (q + 1)
            require(a <= left < right <= b, "invalid split interval")
            narrow(r, a, left)
            visit()
            narrow(r, right, b)
            visit()
            narrow(r, a, b)

    visit()
    require(steps is None or next(steps, None) is None, "extra proof steps")
    require(nodes == 2 * (duals + rays) - 1, "incomplete tree")
    return nodes, duals, rays


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("point", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write-tree", type=Path, help="save a checked preorder proof")
    mode.add_argument(
        "--replay", type=Path, help="verify a saved tree without LP calls"
    )
    args = parser.parse_args()
    if args.write_tree is not None and args.write_tree.resolve() in (
        args.archive.resolve(),
        args.point.resolve(),
    ):
        parser.error("proof output must differ from both inputs")
    digest = hashlib.sha256(args.archive.read_bytes()).hexdigest()
    data = read(args.archive, args.point)
    if args.replay is not None:
        with args.replay.open() as stream:
            nodes, duals, rays = prove(*data, replay=stream)
    else:
        record = io.StringIO() if args.write_tree is not None else None
        nodes, duals, rays = prove(*data, record=record)
        if record is not None:
            args.write_tree.write_text(record.getvalue())
    print("archive\tsha256\tobjective\tnodes\tdual_bounds\tcontradictions")
    print(args.archive.name, digest, data[0], nodes, duals, rays, sep="\t")


if __name__ == "__main__":
    main()
