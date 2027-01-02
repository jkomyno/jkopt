"""Large delivery volumes with independently priced same-day service."""

from random import Random

from check_shared_vehicles import Date, Schedule, Truck, by_class, mps as mps

SUITES = ("dense", "packages", "weekday", "regional", "holiday")


def generate(seed, suite):
    rng = Random(99173 * SUITES.index(suite) + seed)
    n = {"regional": 5, "holiday": 4}.get(suite, 3)
    count = {"weekday": 5, "holiday": 3}.get(suite, 2)
    goods = 4 if suite == "packages" else 2
    sizes = rng.choice(((1, 2), (2, 3), (3, 5), (1, 1)))
    dates = []
    for _ in range(count):
        q = tuple(rng.randint(19, 83) for _ in range(n * goods))
        supply = tuple(by_class(q, n))
        totals = [s * a for s, a in zip(supply, sizes, strict=True)]
        room = max(totals) + rng.randrange(8)
        small = rng.randint(min(totals) // 3, max(totals))
        fee = tuple(rng.randint(10, 39) for _ in range(n))
        discount = tuple(t - rng.randint(1, t // 2) for t in fee)
        prices = (Truck(small, discount), Truck(room, fee), Truck(room, fee))
        dates.append(Date(q, (), supply, prices))
    penalty = (1 + sum(2 * sum(d.trucks[-1].fees) for d in dates)) * max(sizes)
    days = [d._replace(penalty=(penalty,) * len(d.demand)) for d in dates]
    return Schedule(n, sizes, days, False)


def optimum(data):
    """Price the generated family by enumerating complete customer stops.

    Fix visits and each truck's class. In volume units, the supply,
    vehicle and order balances form a flow network with integral
    capacities. Some optimum has integral volumes, even if it delivers
    fractions of a product. One unit of delayed volume costs more than
    all the regular visits, which suffice to deliver everything on time.

    With no delay, any split at a customer can move entirely to a regular
    truck of the same class. The discount truck serves one class only.
    """
    n, sizes, days, _ = data
    all_fees = sum(2 * sum(d.trucks[-1].fees) for d in days)
    cost = all_fees
    for d in days:
        cheap, regular, other = d.trucks
        if (
            other != regular
            or min(d.demand) <= 0
            or min(d.penalty) <= all_fees * max(sizes)
            or tuple(by_class(d.demand, n)) != d.supply
            or any(q * s > regular.capacity for q, s in zip(d.supply, sizes, strict=True))
        ):
            raise ValueError("outside the same-day service family")
        saving = 0
        for k, size in enumerate(sizes):
            volume = [size * sum(d.demand[n * k + j::2 * n]) for j in range(n)]
            for mask in range(1 << n):
                chosen = [j for j in range(n) if mask >> j & 1]
                if sum(volume[j] for j in chosen) <= cheap.capacity:
                    discount = sum(regular.fees[j] - cheap.fees[j] for j in chosen)
                    saving = max(saving, discount)
        cost -= saving
    return cost
