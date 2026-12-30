"""Enumerate costs of fixed-charge transportation plans with integer margins.

Fixing the opening decisions leaves an integral bipartite flow problem.
With nonnegative setup fees an unused lane can always close. This oracle
checks every plan within a proposed integer cost, charging only lanes
with a positive shipment. It does all pricing and matching in Python.
"""

from bisect import bisect_right
from operator import add


def combine(a, b, n):
    # Every sum from 0 to the total capacity is achievable.
    rb = b[::-1]
    p = len(b) - 1
    return [
        min(map(add, a[max(0, k - p) : k + 1], rb[max(0, p - k) :]))
        for k in range(min(n + 1, len(a) + p))
    ]


def inputs(case):
    if case.flow_unit != 1 or case.price_unit != 1:
        raise ValueError("enumerate in original integer units")
    if sum(case.supply) != sum(case.demand):
        raise ValueError("inconsistent totals")
    margin = case.supply + case.demand
    if not margin or not all(type(q) is int and q > 0 for q in margin):
        raise ValueError("positive integer margins required")
    offset = len(case.supply)
    data = {}
    for (i, j), (c, r) in case.prices.items():
        if not (0 <= i < offset and 0 <= j < len(case.demand)):
            raise ValueError("unknown site")
        if type(c) is not int or c < 0 or type(r) is not int:
            raise ValueError("expected nonnegative setup and signed integer rate")
        limit = case.cap(i, j)
        if type(limit) is not int or not 0 <= limit <= min(
            case.supply[i], case.demand[j]
        ):
            raise ValueError("invalid capacity")
        if limit:
            data[i, j + offset] = [0] + [c + r * q for q in range(1, limit + 1)]
    available = [0] * len(margin)
    for (i, j), prices in data.items():
        available[i] += len(prices) - 1
        available[j] += len(prices) - 1
    if any(n < q for n, q in zip(available, margin, strict=True)):
        raise ValueError("insufficient incident capacity")
    return margin, data


def hints(margin, data, scale, rounds):
    # Suggest a split by balancing marginal costs. The verifier
    # below accepts arbitrary integer splits on the same lanes.
    edges = sorted(data, key=lambda e: data[e][-1] / (len(data[e]) - 1), reverse=True)
    share = {}
    for i, j in edges:
        share[i, j] = share[j, i] = [v * scale // 2 for v in data[i, j]]
    prior = None
    for _ in range(rounds):
        forward = [[0] for _ in margin]
        past = {}
        for i, j in edges[::-1]:
            for a, b in ((i, j), (j, i)):
                past[a, b] = forward[a]
                forward[a] = combine(forward[a], share[a, b], margin[a])
        bound = sum(v[t] for t, v in zip(margin, forward, strict=True))
        if bound == prior:
            break
        prior = bound
        active = [[0] for _ in margin]
        for i, j in edges:
            values = data[i, j]
            v = combine(active[i], past[i, j], margin[i])[::-1]
            w = combine(active[j], past[j, i], margin[j])[::-1]
            if len(v) == margin[i] + 1 and len(w) == margin[j] + 1:
                share[i, j] = [
                    (scale * price + w[q] - w[0] - v[q] + v[0]) // 2
                    for q, price in enumerate(values)
                ]
                share[j, i] = [
                    scale * price - x
                    for x, price in zip(share[i, j], values, strict=True)
                ]
            for a, b in ((i, j), (j, i)):
                active[a] = combine(active[a], share[a, b], margin[a])
        edges.reverse()
    return {e: share[e] for e in edges}


def conditional(margin, data, scale, split):
    # Reconstruct the complement for every possible quantity from the
    # original charge. Correctness is independent of the split proposal.
    share = [{} for _ in margin]
    for (i, j), amount in data.items():
        v = split[i, j]
        if len(v) != len(amount) or any(type(x) is not int for x in v):
            raise ValueError("invalid cost split")
        share[i][j] = v
        share[j][i] = [scale * c - v[q] for q, c in enumerate(amount)]
    lowest = []
    penalty = [{} for _ in margin]
    for i, needed in enumerate(margin):
        fees = share[i]
        # Leave one neighbor out. The cost of the remainder gives the
        # exact cheapest payment conditional on a given shipment.
        prefix = [[0]]
        for prices in fees.values():
            prefix.append(combine(prefix[-1], prices, needed))
        best = prefix[-1][needed]
        lowest.append(best)
        suffix = [0]
        for j in reversed(fees):
            price = fees[j]
            prefix.pop()
            rest = combine(prefix[-1], suffix, needed)
            penalty[i][j] = [
                x + rest[needed - q] - best if needed - q < len(rest) else None
                for q, x in enumerate(price)
            ]
            suffix = combine(suffix, price, needed)
    return share, penalty, lowest


def options(margin, conditional_costs, scale, target):
    share, penalty, lowest = conditional_costs
    room = target * scale - sum(lowest)
    if room < 0:
        return room, None
    lists = []
    for i, needed in enumerate(margin):
        opts = []
        for j, price in share[i].items():
            # Charge our own share and an admissible loss from each
            # distinct neighbor. Use only our share when matching.
            rows = [
                (q, v, v + extra)
                for q, (v, extra) in enumerate(zip(price, penalty[j][i], strict=True))
                if extra is not None
            ]
            opts.append((j, rows))
        valid = local_allocations(opts, needed, len(margin), lowest[i], room)
        if not valid:
            return room, None
        lists.append(sorted(valid))
    return room, lists


def local_allocations(opts, needed, count, base, room):
    # For each prefix compute the minimum charge at every quantity.
    bounds = [{0: 0}]
    for _, rows in opts:
        costs = {}
        for q, _, price in rows:
            for k, v in bounds[-1].items():
                if q + k <= needed and (q + k not in costs or price + v < costs[q + k]):
                    costs[q + k] = price + v
        bounds.append(costs)
    plan = [0] * count
    valid = []

    def visit(t, left, spent, due):
        if left not in bounds[t] or spent + bounds[t][left] > base + room:
            return
        if t == 0:
            valid.append((due - base, tuple(plan)))
            return
        j, rows = opts[t - 1]
        for q, x, v in rows:
            if q > left:
                break
            plan[j] = q
            visit(t - 1, left - q, spent + v, due + x)

    visit(len(opts), needed, 0, 0)
    return valid


def matches(data, lists, room):
    if lists is None:
        return
    n = len(lists)
    # A Python integer represents a whole set of allocations. Bit zero
    # is the cheapest. Intersections enforce agreement on a lane.
    supports = [{} for _ in range(n)]
    for i, j in data:
        for a, b in ((i, j), (j, i)):
            bits = {}
            for k, (_, plan) in enumerate(lists[a]):
                q = plan[b]
                bits[q] = bits.get(q, 0) | (1 << k)
            supports[a][b] = bits
    costs = [[loss for loss, _ in row] for row in lists]
    chosen = [None] * n

    def visit(available, left):
        if not available:
            yield {e: chosen[e[0]][e[1]] for e in data}
            return
        best = {}
        for i, bits in available.items():
            best[i] = costs[i][(bits & -bits).bit_length() - 1]
        free = left - sum(best.values())
        if free < 0:
            return
        counts = []
        for i, bits in available.items():
            limit = bisect_right(costs[i], free + best[i])
            mask = bits & ((1 << limit) - 1)
            counts.append((mask.bit_count(), i, mask))
        _, i, bits = min(counts)
        rest = available.copy()
        del rest[i]
        linked = supports[i].keys() & rest.keys()
        while bits:
            k = (bits & -bits).bit_length() - 1
            bits &= bits - 1
            price, chosen[i] = lists[i][k]
            for j in linked:
                rest[j] = available[j] & supports[j][i].get(chosen[i][j], 0)
                if not rest[j]:
                    break
            else:
                yield from visit(rest, left - price)

    yield from visit({i: (1 << len(row)) - 1 for i, row in enumerate(lists)}, room)


def plans(case, target, rounds=24):
    """Yield every integral shipment plan through an inclusive cost limit.

    Each key is a supplier index and a buyer index in the concatenated
    margin vector. With no limit, stop after the first nonempty cost
    window. Its minimum is the global optimum.
    """
    if target is not None and type(target) is not int:
        raise ValueError("nonintegral cutoff")
    margin, data = inputs(case)
    scale = 2048
    split = hints(margin, data, scale, rounds)
    costs = conditional(margin, data, scale, split)
    lower = (sum(costs[2]) + scale - 1) // scale
    cap = sum(max(v) for v in data.values())
    width = max(1, abs(lower) // 128)
    while True:
        limit = target if target is not None else min(cap, lower + width)
        room, lists = options(margin, costs, scale, limit)
        found = False
        for plan in matches(data, lists, room):
            amount = sum(data[e][q] for e, q in plan.items())
            totals = [0] * len(margin)
            for (i, j), qty in plan.items():
                totals[i] += qty
                totals[j] += qty
            if amount > limit or tuple(totals) != margin:
                raise ValueError("inconsistent joint assignment")
            found = True
            yield amount, plan
        if found or target is not None or limit >= cap:
            return
        width *= 2


def optimum(case, target=None):
    """Return the integer optimum, or None when no plan fits the limit."""
    return min((amount for amount, _ in plans(case, target)), default=None)
