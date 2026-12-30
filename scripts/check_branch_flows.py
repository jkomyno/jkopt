# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check fixed-charge transshipment against flow enumeration on each path cut."""

from itertools import pairwise
from random import Random

from check_network_charges import Arc, Case, mps
from compare_known_milp import panel_options, run_panel, seeded_panel

SMALL = ("nested", "ties", "shared", "pinched")
LARGE = ("corridor", "detours", "bottlenecks", "forks")
TERMINALS = ("feeder", "crossing")
DISTRIBUTION = ("stations", "ladders")


def shortcuts(rng, suite):
    n = rng.randint(4, 10) if suite in SMALL else rng.randint(42, 155)
    # Choose the net amount crossing each cut first. Every shortcut
    # crossing that cut draws from the same amount as the path edge.
    amounts = [rng.randint(1, 5) for _ in range(n - 1)]
    demand = [-amounts[0]] + [a - b for a, b in pairwise(amounts)] + [amounts[-1]]
    fees = [rng.randint(1, 25) for _ in amounts]
    path = [Arc(i, i + 1, max(amounts), 0, fee) for i, fee in enumerate(fees)]
    other = []

    # Compose intervals in random order so shortcut endpoints may
    # coincide, nest, or be disjoint. A larger graph uses many blocks.
    start = 0
    while start < n - 1:
        end = n - 1 if suite in SMALL else min(start + rng.randint(3, 10), n - 1)
        intervals = [(i, i + 1) for i in range(start, end)]
        longer = []
        while len(intervals) > 1:
            i = rng.randrange(len(intervals) - 1)
            long = intervals[i][0], intervals[i + 1][1]
            longer.append(long)
            intervals[i : i + 2] = [long]

        short = rng.randrange(start, end)
        amount = amounts[short]
        if suite in ("ties", "shared", "pinched", "bottlenecks"):
            fee = 0 if suite == "shared" else fees[short]
            room = max(1, amount - 1)
            path[short] = Arc(short, short + 1, room, 0, fee)
            limit = amount if suite == "ties" else 1
            other.append(Arc(short, short + 1, limit, 0, fee))

        for a, b in rng.sample(longer, min(3, len(longer))):
            limit = max(amounts)
            if suite in ("pinched", "detours", "bottlenecks"):
                limit = rng.randint(1, min(amounts[a:b]))
            other.append(Arc(a, b, limit, 0, rng.randint(1, sum(fees[a:b]) + 2)))
        start = end

    return demand, path + other


def forks(rng):
    # Different paths between junctions have distinct internal
    # suppliers and customers. No path visits all vertices.
    arcs = []
    start = 0
    for _ in range(rng.randint(9, 18)):
        paths = []
        v = start
        for _ in range(rng.randint(2, 3)):
            length = rng.randint(1, 3)
            paths.append([start, *range(v + 1, v + length + 1)])
            v += length
        end = v + 1
        if rng.getrandbits(1):
            paths.append([start])
        for path in paths:
            for a, b in pairwise([*path, end]):
                arcs.append(Arc(a, b, rng.randint(1, 4), 0, rng.randint(0, 39)))
        start = end
    demand = [0] * (start + 1)
    for edge in arcs:
        amount = rng.randint(0, edge.limit)
        demand[edge.tail] -= amount
        demand[edge.head] += amount
    return demand, arcs


def terminals(rng, suite):
    # One supplier and several delivery sites, or the reverse. Bypasses
    # either nest or cross, so only some networks reduce to one lane.
    n = rng.randint(42, 130)
    volume = rng.randint(10, 22) if suite == "stations" else rng.randint(3, 8)
    demand = [-volume] + [0] * (n - 1)
    for i in [*rng.sample(range(1, n - 1), volume - 1), n - 1]:
        demand[i] = 1
    arcs = [Arc(i, i + 1, volume, 0, rng.randint(1, 18)) for i in range(n - 1)]
    start = 0
    while start + 3 < n:
        end = min(start + rng.randint(3, 10), n - 1)
        a, b = sorted(rng.sample(range(start + 1, end), 2))
        bypasses = (
            [(start, end), (a, b)] if suite == "feeder" else [(start, b), (a, end)]
        )
        for u, v in bypasses:
            arcs.append(Arc(u, v, volume, 0, rng.randint(1, 12 * (v - u))))
        start = end
    return demand, arcs


def ladders(rng):
    # Two parallel routes with diagonal links between successive
    # stops. Some deliveries need two units and some stops are free.
    stages = rng.randint(10, 19)
    demand = [0] * (2 * stages + 1)
    pairs = [(0, 1), (0, 2)]
    for i in range(stages):
        a, b = 2 * i + 1, 2 * i + 2
        demand[rng.choice((a, b))] = rng.choice((1, 1, 2))
        if i:
            pairs.extend([(a - 2, a), (b - 2, b)])
            pairs.append(rng.choice(((a - 2, b), (b - 2, a))))
        if rng.getrandbits(1):
            pairs.append((a, b))
    demand[0] = -sum(demand)
    arcs = [Arc(u, v, -demand[0], 0, rng.randint(0, 12)) for u, v in pairs]
    return demand, arcs


def generate(seed, suite):
    if suite not in SMALL + LARGE + TERMINALS + DISTRIBUTION:
        raise ValueError(f"unknown route family {suite}")
    rng = Random(seed)
    if suite == "ladders":
        demand, arcs = ladders(rng)
    elif suite in TERMINALS or suite == "stations":
        demand, arcs = terminals(rng, suite)
    elif suite == "forks":
        demand, arcs = forks(rng)
    else:
        demand, arcs = shortcuts(rng, suite)
    if seed % 2:
        demand = [-b for b in demand]
        arcs = [edge._replace(tail=edge.head, head=edge.tail) for edge in arcs]
    return Case(tuple(demand), tuple(arcs))


def send(arcs, next_states, k, left, cost, pending):
    if k == len(arcs):
        if left == 0:
            key = tuple(sorted(pending))
            if key not in next_states or cost < next_states[key]:
                next_states[key] = cost
        return
    dest, limit, fee = arcs[k]
    send(arcs, next_states, k + 1, left, cost, pending)
    for q in range(1, min(limit, left) + 1):
        send(arcs, next_states, k + 1, left - q, cost + fee, (*pending, (dest, q)))


def optimum(case):
    """Enumerate flows between consecutive cuts of a topological ordering."""
    n = len(case.demand)
    if n < 2 or not case.arcs or sum(case.demand):
        raise ValueError("unbalanced demand")
    reverse = case.arcs[0].head < case.arcs[0].tail
    start = [[] for _ in range(n)]
    for edge in case.arcs:
        a, b = (edge.head, edge.tail) if reverse else (edge.tail, edge.head)
        if not 0 <= a < b < n or edge.rate:
            raise ValueError("expected one direction and fixed charges")
        start[a].append((b, edge.limit, edge.fee))

    # Keys give all amounts already on the way to each destination.
    # After discharging at i, distribute its remaining supply over
    # *every* outbound lane, one at a time. Paths through the same
    # state have identical future options. Keep the cheapest bill.
    states = {(): 0}
    for i, arcs in enumerate(start):
        next_states = {}
        for arrivals, bill in states.items():
            ready = sum(q for v, q in arrivals if v == i)
            ready += case.demand[i] if reverse else -case.demand[i]
            future = tuple((v, q) for v, q in arrivals if v > i)

            if ready >= 0:
                send(arcs, next_states, 0, ready, bill, future)
        states = next_states
    if () not in states:
        raise ValueError("no feasible flow")
    return states[()]


if __name__ == "__main__":
    opts = panel_options(__doc__, SMALL + LARGE + TERMINALS + DISTRIBUTION, 485063)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {"vertices": len(case.demand)},
    )
