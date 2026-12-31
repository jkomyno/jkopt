"""Large production orders with independently priced capacity deficits.

Compare making each order on its due date with carrying inventory. After
substitution of the balance equations, one unit entering a date costs
the previous unit price plus holding less the current price. Closing a
setup saves its fee but requires carrying at least that date's demand.
All these net costs must be nonnegative for this reference calculation.

In a run of overloaded dates, either some setup closes, costing at least
the cheapest such change, or all remain open. In the latter case the
entering inventory must cover every remaining deficit of the run. Sum
these lower bounds across disjoint runs, then require a feasible witness
at exactly that cost. Refuse cases where the bound fails to be tight.
"""

from random import Random

from check_shared_lots import Plan, Stage, mps as mps

SUITES = ("partial", "whole", "variable", "successive", "wide")


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown early production case {suite}")
    rng = Random(seed)
    n = rng.randint(8, 24)
    m = rng.randint(4, 12) if suite != "wide" else rng.randint(17, 26)
    products = []
    for _ in range(m):
        demand = [rng.randint(950, 1950) for _ in range(n)]
        price = [rng.randrange(5) for _ in range(n)]
        rate = [rng.randint(5, 12) for _ in range(n)]
        path = []
        for t, d in enumerate(demand):
            full = rate[t] * d
            setup = rng.randint(1, full // 4)
            if suite == "whole":
                setup = full - rng.randint(1, 500)
            elif suite in ("variable", "wide"):
                setup = rng.randint(1, full)
            holding = 0 if t == n - 1 else rate[t + 1] + price[t + 1] - price[t]
            limit = d + rng.randint(3000, 11000)
            stock = rng.randint(4500, 12500)
            path.append(Stage(d, limit, stock, setup, price[t], holding, rng.randrange(160)))
        products.append(path)
    stages = tuple(zip(*products, strict=True))
    loads = [sum(s.demand + s.time for s in row) for row in stages]
    cap = [load + rng.randint(5000, 9000) for load in loads]
    t = rng.randint(1, 3)
    while t < n:
        length = rng.randint(2, 3) if suite == "successive" else 1
        for i in range(t, min(n, t + length)):
            deficit = rng.randint(5, 28) if length > 1 else rng.randint(125, 900)
            cap[i] = loads[i] - deficit
        t += length + rng.randint(1, 3)
    return Plan(stages, tuple(cap), bool(seed % 2))


def witness(plan, stock):
    """Check all production, stock, setup and line limits in original units."""
    total = 0
    for t, (row, cap) in enumerate(zip(plan.stages, plan.capacity, strict=True)):
        used = 0
        for j, s in enumerate(row):
            end = stock[t + 1][j]
            q = s.demand + end - stock[t][j]
            if not (0 <= end <= s.stock and 0 <= q <= s.limit):
                raise ValueError("stock or production out of bounds")
            used += q + (s.time if q else 0)
            total += q * s.unit + end * s.holding + (s.setup if q else 0)
        if used > cap:
            raise ValueError("capacity exceeded")
    return total


def optimum(plan):
    n = len(plan.stages)
    m = len(plan.stages[0])
    stock = [[0] * m for _ in range(n + 1)]
    lower = 0
    deficit = []
    rates = []
    for t, (row, cap) in enumerate(zip(plan.stages, plan.capacity, strict=True)):
        if len(row) != m:
            raise ValueError("inconsistent product count")
        deficit.append(sum(s.demand + s.time for s in row) - cap)
        cost = []
        for j, s in enumerate(row):
            if min(s) < 0 or s.demand == 0:
                raise ValueError("expected nonnegative charges and positive demand")
            lower += s.setup + s.unit * s.demand
            if t:
                prev = plan.stages[t - 1][j]
                rate = prev.unit + prev.holding - s.unit
                if rate * s.demand < s.setup:
                    raise ValueError("an early order can save money even without a deficit")
                cost.append(rate)
        rates.append(cost)
    if deficit[0] > 0:
        raise ValueError("first date needs prior stock")

    t = 1
    while t < n:
        if deficit[t] <= 0:
            t += 1
            continue
        start = t
        while t < n and deficit[t] > 0:
            t += 1
        close, date, product = min(
            (rates[i][j] * s.demand - s.setup, i, j)
            for i in range(start, t)
            for j, s in enumerate(plan.stages[i])
        )
        carry = required = 0
        for i in reversed(range(start, t)):
            required += deficit[i]
            j = min(range(m), key=rates[i].__getitem__)
            stock[i][j] = required
            carry += rates[i][j] * required
        if close < carry:
            for i in range(start, t):
                stock[i] = [0] * m
            stock[date][product] = plan.stages[date][product].demand
        lower += min(close, carry)
    if witness(plan, stock) != lower:
        raise ValueError("constructed schedule does not attain the lower bound")
    return lower
