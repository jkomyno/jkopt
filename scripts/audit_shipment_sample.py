# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay one-thread HiGHS comparisons independent of jkopt.

Use the original MPS for direct checks. For larger networks, enumerate
all vehicle routes and select them with binary links, or vice versa.
Any mixture of routes with integral link averages uses identical links.
The route formulation has neither start/end variables nor rank inequalities.
"""

import argparse
from itertools import pairwise, permutations
from math import inf, isclose, isfinite
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import highspy as hi
from check_shipment_sample import instance, references


def check(status):
    if status != hi.HighsStatus.kOk:
        raise RuntimeError(f"HiGHS returned {status}")


def routes(n, arcs, limit):
    for hops in range(1, limit + 1):
        for stops in permutations(range(n), hops + 1):
            route = set(pairwise(stops))
            if route <= arcs:
                yield route


def support(n, arcs, u, v):
    available = [a for a in range(n) if a not in (u, v)]
    usable = set()
    for j in range(len(available) + 1):
        for mid in permutations(available, j):
            route = set(pairwise((u, *mid, v)))
            if route <= arcs:
                usable.update(route)
    return sorted(usable)


def enumerate_model(h, case, method):
    n, k = case.count, len(case.fees)
    arcs = set(case.arcs)
    paths = list(routes(n, arcs, case.limit))
    rng = Random(case.seed + 3457513)
    costs, integer = [], []
    lower, upper, offsets = [], [], [0]
    cols, coefficients = [], []

    def column(cost=0, bit=False):
        if bit:
            integer.append(len(costs))
        costs.append(float(cost))
        return len(costs) - 1

    def add(terms, lo=-inf, hi=0):
        for index, value in terms:
            cols.append(index)
            coefficients.append(float(value))
        offsets.append(len(cols))
        lower.append(float(lo))
        upper.append(float(hi))

    # Each carrier has exactly one route if active. Relabel the
    # chosen routes so that the cheaper carriers are used first.
    active = [column(fee, True) for fee in sorted(case.fees)]
    links = []
    capacity = {}
    binary_routes = method == "routes"
    for i in range(k):
        choices = [column(bit=binary_routes) for _ in paths]
        links.append({e: column(bit=not binary_routes) for e in case.arcs})
        add([(a, 1) for a in choices] + [(active[i], -1)], 0, 0)
        for e, a in links[-1].items():
            add(
                [(a, -1)]
                + [(s, 1) for s, p in zip(choices, paths, strict=True) if e in p],
                0,
                0,
            )
            capacity[i, e] = [(a, -case.capacity)]
        if i:
            add([(active[i], 1), (active[i - 1], -1)])
            if method in ("ordered", "unpresolved"):
                # All carriers have the same limits and permissions.
                add(
                    [
                        (a, (q + 1) * s)
                        for r, s in [(i, 1), (i - 1, -1)]
                        for q, a in enumerate(links[r].values())
                    ]
                )

    def balance(flow, stop):
        return [(x, 1 if e[0] == stop else -1) for e, x in flow.items() if stop in e]

    for src, dst, demand in case.orders:
        usable = support(n, arcs, src, dst)
        flows = []
        for i in range(k):
            flow = {e: column(case.rate) for e in usable}
            flows.append(flow)
            for e, x in flow.items():
                capacity[i, e].append((x, demand))
                add([(x, 1), (links[i][e], -1)])
        for e in usable:
            add([(f[e], 1) for f in flows], hi=1)
        for u in range(n):
            locked = u not in case.transfers
            if case.private and u not in (src, dst):
                locked = bool(rng.randrange(3))
                if locked:
                    # The serializer can omit any one carrier equation.
                    rng.randrange(1 + k)
            if u in (src, dst) or not locked:
                supply = int(u == src) - int(u == dst)
                add([a for f in flows for a in balance(f, u)], supply, supply)
            else:
                for f in flows:
                    add(balance(f, u), 0, 0)

    for terms in capacity.values():
        add(terms)

    # Count departures with at least enough total capacity to move
    # all shipments from inside this set to its complement.
    for mask in range(1, (1 << n) - 1):
        inside = {u for u in range(n) if mask >> u & 1}
        volume = sum(d for u, v, d in case.orders if u in inside and v not in inside)
        if volume:
            add(
                [
                    (a, 1)
                    for f in links
                    for (u, v), a in f.items()
                    if u in inside and v not in inside
                ],
                -(-volume // case.capacity),
                inf,
            )
    check(
        h.addCols(
            len(costs), costs, [0.0] * len(costs), [1.0] * len(costs), 0, [], [], []
        )
    )
    check(h.changeColsIntegrality(len(integer), integer, [1] * len(integer)))
    check(h.addRows(len(lower), lower, upper, len(cols), offsets, cols, coefficients))


def replay(record, timeout, direct=False):
    case, text = instance(record)
    method = "mps" if direct else record["method"]
    h = hi.Highs()
    h.silent()
    check(h.setOptionValue("threads", 1))
    check(h.setOptionValue("time_limit", timeout))
    tol = 1e-8 if method == "links" else 1e-10
    for key in [
        "mip_feasibility_tolerance",
        "primal_feasibility_tolerance",
        "dual_feasibility_tolerance",
    ]:
        check(h.setOptionValue(key, tol))
    check(h.setOptionValue("mip_rel_gap", 0.0))
    check(h.setOptionValue("mip_abs_gap", 0.0))
    if method == "mps":
        with TemporaryDirectory() as tmp:
            model = Path(tmp) / "network.mps"
            model.write_text(text)
            check(h.readModel(str(model)))
    else:
        enumerate_model(h, case, method)
        if method == "unpresolved":
            check(h.setOptionValue("presolve", "off"))
    h.run()
    status = h.getModelStatus()
    value = h.getObjectiveValue()
    bound = h.getInfo().mip_dual_bound
    if record["status"] == "inf":
        ok = status == hi.HighsModelStatus.kInfeasible
    else:
        expected = float(record["objective"])
        ok = status == hi.HighsModelStatus.kOptimal and all(
            isclose(x, expected, rel_tol=0.0, abs_tol=1e-8) for x in (value, bound)
        )
    return method, status.name, value, bound, ok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", help="exact names in the sample table")
    parser.add_argument(
        "--direct", action="store_true", help="always solve the original MPS"
    )
    parser.add_argument("--seconds", type=float, default=60)
    args = parser.parse_args()
    cases = {r["name"]: r for r in references()}
    if (
        not isfinite(args.seconds)
        or args.seconds <= 0
        or (args.only and set(args.only) - cases.keys())
    ):
        parser.error("expected a positive time limit and valid sample names")
    passed = True
    for name in args.only or cases:
        info = replay(cases[name], args.seconds, args.direct)
        print(name, *info, sep="\t", flush=True)
        passed &= info[-1]
    return int(not passed)


if __name__ == "__main__":
    raise SystemExit(main())
