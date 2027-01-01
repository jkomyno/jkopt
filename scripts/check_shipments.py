"""Generate small capacitated path problems with independently derived optima."""

from fractions import Fraction
from itertools import pairwise, permutations, product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

CROSSINGS = ("transfer", "turn")
SUITES = ("hub", "branch", "overflow", "corridor", "express")


class Case(NamedTuple):
    seed: int
    count: int
    fees: list[int]
    capacity: int
    arcs: tuple[tuple[int, int], ...]
    orders: list[tuple[int, int, int]]
    transfers: set[int]
    limit: int
    rate: float
    cost: Fraction | None
    minimum: int | None = None
    private: bool = False


def generate(seed, suite):
    rng = Random(seed)
    k = rng.randint(2, 4)
    cap = rng.randint(70, 260)
    transfers = set()
    if suite == "hub":
        # Each path can cover at most one source and one sink. All
        # shipments must pass through the hub, where they may transfer.
        k = rng.randint(2, 3)
        n = 2 * k + 1
        limit = 2
        transfers.add(k)
        arcs = [(i, k) for i in range(k)] + [(k, i) for i in range(k + 1, n)]
        orders = [
            (i, j, rng.randint(2, cap // k))
            for i, j in product(range(k), range(k + 1, n))
        ]
        cost = 2 * len(orders)
    elif suite == "branch":
        # All k vehicles must leave the origin by volume. At most k
        # of k + 1 destinations can be direct. The last delivery fits
        # in the spare room on two of the first k routes combined.
        n = k + 2
        limit = 2
        spare = [rng.randint(cap // 10, cap // 5) for _ in range(k)]
        last = max(spare) + min(spare) // 2
        orders = [(0, i + 1, cap - r) for i, r in enumerate(spare)]
        orders.append((0, k + 1, last))
        arcs = [(u, v) for u, v in permutations(range(n), 2) if v]
        cost = len(orders) + 1
    elif suite == "overflow":
        # Each branch needs its own departure. Only one direct vehicle
        # remains for an oversized shipment. Send its excess on a branch.
        n = k + 1
        limit = 2
        extra = rng.randint(1, cap // 6)
        orders = [(0, v, rng.randint(cap // 2, cap - extra)) for v in range(1, k)]
        orders.append((0, k, cap + extra))
        arcs = [(0, k)] + [e for v in range(1, k) for e in ((0, v), (v, k))]
        cost = k + Fraction(extra, cap + extra)
    elif suite == "corridor":
        # Two opposite paths cover all demands. Each pair pays for
        # exactly the separating links, with no possible shortcut.
        k = 2
        n = rng.randint(3, 6)
        limit = n - 1
        arcs = [(i, j) for i, j in permutations(range(n), 2) if abs(i - j) == 1]
        orders = [
            (i, j, rng.randint(1, 25))
            for i, j in permutations(range(n), 2)
            if abs(i - j) == n - 1 or rng.randrange(3)
        ]
        cap = max(
            sum(d for a, b, d in orders if a <= u < v <= b or b <= v < u <= a)
            for u, v in arcs
        ) + rng.randrange(7)
        transfers = {v for v in range(1, n - 1) if rng.randrange(2)}
        cost = sum(abs(a - b) for a, b, _ in orders)
    elif suite == "express":
        # Distinct large first deliveries force k departures. The union
        # of the paths we construct can deliver everything directly.
        n = rng.randint(max(4, k + 1), 6)
        limit = n - 1
        arcs = set()
        for v in rng.sample(range(1, n), k):
            rest = [u for u in range(1, n) if u != v]
            rng.shuffle(rest)
            arcs.update(pairwise([0, v, *rest]))
        arcs = sorted(arcs)
        orders = [
            (
                u,
                v,
                rng.randint(cap - cap // (k + 1), cap)
                if u == 0
                else rng.randint(1, cap),
            )
            for u, v in arcs
        ]
        cost = len(orders)
        transfers = {v for v in range(n) if rng.randrange(2)}
    elif suite in ("transfer", "turn"):
        # A path has two legs, so it leaves any given stop at most once.
        # Extra links, labels and permissions may vary freely.
        n = rng.randint(5, 6)
        a, b, c, d, e = rng.sample(range(n), 5)
        limit = 2
        transfers = {u for u in range(n) if rng.randrange(2)}
        if suite == "transfer":
            # At least five departures are necessary. Among the five
            # direct links only two pairs can be consecutive, and both
            # share d -> b. Three paths can use at most four distinct
            # direct links. Send e -> d via c and a, sharing capacity
            # with e -> c and a -> d. The three routes are a,d,b and
            # e,c,d and e,a,b. A fourth vehicle permits direct service.
            k = rng.randint(3, 4)
            x, y = (rng.randint(1, cap // 4) for _ in range(2))
            split = max(x, y) + rng.randint(1, min(x, y))
            transfers.add(a)
            orders = [
                (a, d, cap - x),
                (e, d, split),
                (a, b, rng.randint(x + 1, cap)),
                (d, b, rng.randint(1, cap)),
                (e, c, cap - y),
            ]
            required = {(c, d), (e, a)}
            cost = 6
        else:
            # At least two vehicles must depart e. Both e-bound
            # orders can precede a departure on a simple path.
            k = rng.randint(2, 4)
            orders = [
                (e, b, rng.randint(cap // 2 + 1, cap)),
                (a, e, rng.randint(1, cap)),
                (e, a, rng.randint(cap // 2 + 1, cap)),
                (d, e, rng.randint(1, cap)),
            ]
            required = set()
            cost = 4
        required.update((u, v) for u, v, _ in orders)
        arcs = [
            (u, v)
            for u, v in permutations(range(n), 2)
            if (u, v) in required or rng.randrange(3)
        ]
        rng.shuffle(arcs)
        rng.shuffle(orders)
        rate = rng.choice((0.125, 0.75, 1, 3, 8, 24))
        fees = [rng.randint(1, 16) for _ in range(k)]
        minimum = 3 if suite == "transfer" else 2
        return Case(
            seed,
            n,
            fees,
            cap,
            tuple(arcs),
            orders,
            transfers,
            limit,
            rate,
            Fraction(cost),
            minimum,
        )
    else:
        raise ValueError(f"unknown shipment suite {suite}")
    fees = [rng.randint(3, 80) for _ in range(k)]
    rate = rng.choice((0.125, 0.75, 1, 3, 8))
    return Case(
        seed, n, fees, cap, tuple(arcs), orders, transfers, limit, rate, Fraction(cost)
    )


def optimum(case):
    if case.cost is None:
        raise ValueError(
            "the reference for an unplanted sample must be obtained separately"
        )
    rate = Fraction(case.rate)
    if case.minimum is not None:
        fees = sorted(case.fees)
        first = sum(fees[: case.minimum]) + rate * case.cost
        if len(fees) > case.minimum:
            return min(first, sum(fees[: case.minimum + 1]) + len(case.orders) * rate)
        return first
    full = sum(case.fees) + rate * case.cost
    if any(d > case.capacity for _, _, d in case.orders):
        # If all cargo fits the branches, the most expensive vehicle
        # can stay idle. The oversized order then uses two legs in full.
        k = len(case.fees)
        if sum(d for _, _, d in case.orders) <= (k - 1) * case.capacity:
            full = min(full, sum(case.fees) - max(case.fees) + (k + 1) * rate)
    return full


def support(arcs, source, target):
    """Keep only arcs lying on a simple path for this shipment."""
    usable = set()

    def trace(u, visited, path):
        if u == target:
            usable.update(path)
            return
        for edge in arcs:
            a, b = edge
            if a == u and b not in visited:
                trace(b, visited | {b}, [*path, edge])

    trace(source, {source}, [])
    return sorted(usable)


def mps(case, order=None):
    rng = Random(case.seed)
    rows, columns, bounds = {}, {}, {}
    n = case.count
    arcs = case.arcs
    vehicles = range(len(case.fees))

    def var(limit=1, price=0):
        name = f"x{len(columns)}"
        columns[name] = {"obj": price} if price else {}
        bounds[name] = limit
        return name

    def row(coeff, rhs=0, kind="E"):
        name = f"r{len(rows)}"
        scale = rng.choice((-3, -1, 1, 2, 5))
        if kind == "L" and scale < 0:
            kind = "G"
        rows[name] = (kind, rhs * scale)
        for col, value in coeff.items():
            columns[col][name] = scale * value

    links = {}
    for i, fee in enumerate(case.fees):
        active = var(None, fee)
        starts = [var(None) for _ in range(n)]
        ends = [var(None) for _ in range(n)]
        rank = [var(n + 1) for _ in range(n + 1)]
        row(dict.fromkeys(starts, 1), 1)
        route = {}
        for u, v in arcs:
            y = links[i, (u, v)] = route[u, v] = var(None)
            row({y: 1, active: -1}, 0, "L")
            row({rank[u]: 1, rank[v]: -1, y: n + 1}, n, "L")
        for u in range(n):
            row({rank[u]: -1, starts[u]: n + 1}, n, "L")
            row({rank[u]: 1, rank[n]: -1, ends[u]: n + 1}, n, "L")
            coeff = {starts[u]: -1, ends[u]: 1}
            coeff.update(
                {y: 1 if u == a else -1 for (a, b), y in route.items() if u in (a, b)}
            )
            row(coeff)
        row(dict.fromkeys(route.values(), 1), case.limit, "L")
        if rng.randrange(2):
            costs = {y: rng.randint(1, 15) for y in route.values()}
            costs[var(1000, 2048 * case.rate)] = -1
            row(costs, 15 * case.limit, "L")

    draw = Random(case.seed + 3457513)
    loads = {a: {} for a in links}
    for source, target, demand in case.orders:
        total = {}
        parts = [{} for _ in vehicles]
        for edge in support(arcs, source, target):
            q = total[edge] = var(1, case.rate)
            coeff = {q: -1}
            for i in vehicles:
                x = parts[i][edge] = var()
                loads[i, edge][x] = demand
                coeff[x] = 1
                if rng.randrange(2):
                    row({x: 1, links[i, edge]: -1}, 0, "L")
            row(coeff)
        for u in range(n):
            check = [total]
            if u not in (source, target):
                if case.private:
                    # Forbid transfers independently for each order.
                    # One balance can be inferred from all the others.
                    if draw.randrange(3):
                        omitted = draw.randrange(1 + len(parts))
                        check.extend(
                            flow for j, flow in enumerate(parts) if j != omitted
                        )
                elif u not in case.transfers:
                    check.extend(parts)
            for flow in check:
                terms = {
                    x: 1 if a == u else -1 for (a, b), x in flow.items() if u in (a, b)
                }
                if terms:
                    row(terms, int(u == source) - int(u == target))
    for key, coeff in loads.items():
        if coeff:
            row({**coeff, links[key]: -case.capacity}, 0, "L")
    return binary_mps("shipments", rows, columns, bounds, order)
