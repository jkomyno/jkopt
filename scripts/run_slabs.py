"""Exploratory paired postprocessing of the unresolved jkopt seeds."""

import csv
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import highspy as hp
from grid_certificate import forced, require
from slab_certificate import face, objective_scale, simplest, support

clock = time.monotonic
BUDGET = 2.0


def setup(rows, boxes, d, mip):
    h = hp.Highs()
    for key, value in [("output_flag", False), ("threads", 1), ("mip_max_nodes", 128)]:
        h.setOptionValue(key, value)
    n = len(boxes)

    def bounds(pairs):
        return [
            [
                v * d if v is not None else [-hp.kHighsInf, hp.kHighsInf][i]
                for v in column
            ]
            for i, column in enumerate(zip(*pairs))
        ]

    h.addVars(n, *bounds(boxes))
    if mip:
        h.changeColsIntegrality(n, list(range(n)), [1] * n)
    indices, values, starts = [], [], []
    for a, _, _ in rows:
        starts.append(len(indices))
        indices.extend(a)
        values.extend(a.values())
    h.addRows(
        len(rows),
        *bounds([(l, u) for _, l, u in rows]),
        len(indices),
        starts,
        indices,
        values,
    )
    return h


def solve(h, end):
    remaining = end - clock()
    if remaining <= 0:
        return False
    h.setOptionValue("time_limit", h.getRunTime() + remaining)
    h.run()
    return clock() < end and h.getSolution().value_valid


def project(p, rows, boxes, g, rank, end):
    h = setup(rows, boxes, 1, False)
    x, d = p["x"], p["dx"]
    best, proof, tried, valid = g, None, 0, 0

    def score(j):
        return min(x[j] * rank % d, -x[j] * rank % d)

    for j in sorted(range(len(x)), key=score, reverse=True)[:32]:
        if clock() >= end or best == d or not score(j):
            break
        tried += 1
        sides, proofs = [], []
        for sign in [1, -1]:
            h.changeColCost(j, sign)
            if not solve(h, end):
                break
            weights = []
            for i, y in enumerate(h.getSolution().row_dual):
                if abs(y) > 1e-8:
                    t = Fraction(float(y)).limit_denominator(1000000)
                    if t:
                        weights.append([i, t.numerator, t.denominator])
            v = support(rows, boxes, j, sign, weights)
            if v is None:
                break
            sides.append(v)
            proofs.append(weights)
        h.changeColCost(j, 0.0)
        if len(sides) == 2:
            valid += 1
            lo, hi = sides
            require(lo * d <= x[j] <= hi * d, "invalid seed interval")
            bound = g * simplest(g * lo, g * hi)
            if bound > best:
                best, proof = bound, [j, *proofs]
    return best, proof, tried, valid


def arm(p, rows, boxes, g, rank, mode):
    start = clock()
    end = start + BUDGET
    target, proof, tried, valid = g, None, 0, 0
    if mode == "project" and g != p["dx"]:
        target, proof, tried, valid = project(
            p, rows, boxes, g, rank, start + BUDGET / 2
        )
    projected = clock()
    candidate = None
    if target == p["dx"]:
        candidate = p.copy()
    elif clock() < end:
        h = setup(rows, boxes, target, True)
        if solve(h, end):
            candidate = dict(
                p, dx=target, x=list(map(round, h.getSolution().col_value))
            )
            try:
                forced(candidate)
            except ValueError:
                candidate = None
    elapsed = clock() - start
    if elapsed > BUDGET:
        candidate = None
    if candidate and proof:
        candidate["projection"] = proof
    print(
        p["name"],
        mode,
        g,
        target,
        tried,
        valid,
        int(candidate is not None),
        round(1000 * (projected - start), 2),
        round(1000 * elapsed, 2),
        sep="\t",
        flush=True,
    )
    return candidate


def cohort():
    for path in sorted(Path("benchmarks/results").glob("denominator-*-forward.tsv")):
        with path.open() as stream:
            for r in csv.DictReader(stream, delimiter="\t"):
                if r["status"] == "ok" and r["face_divisor"] not in (
                    r["dx"],
                    r["grid"],
                ):
                    yield r["name"], (int(r["dx"]), int(r["face_divisor"]))


if __name__ == "__main__":
    expected = dict(cohort())
    reverse = "--reverse" in sys.argv
    print("name\tmode\tg\ttarget\ttried\tvalid\thit\tprojection_ms\ttotal_ms")
    with open(sys.argv[1], "x") as out:
        for record in sorted((r for r in sys.stdin if " [" in r), reverse=reverse):
            name, d, e, v = record.split(" ", 3)
            if name not in expected:
                continue
            dx, rank = expected.pop(name)
            require(dx == int(d), "seed drift")
            x, y = json.loads("[" + v.replace("] [", "], [") + "]")
            p = {"name": name, "x": x, "y": y, "dx": dx, "dy": int(e)}
            eq, rows, boxes = face(p)
            g = objective_scale(eq)
            winner = None
            for mode in ["project", "base"] if reverse else ["base", "project"]:
                result = arm(p, rows, boxes, g, rank, mode)
                winner = result or winner
            if winner:
                print(json.dumps(winner, separators=(",", ":")), file=out, flush=True)
    require(not expected, str(expected))
