"""Small production plans with one to three shared resource limits.

A site can add local capacity by selecting a subset of upgrades. Only
production consumes the shared resources. Reference costs come from
enumerating local upgrade subsets and then all affordable production
quantities, with integer arithmetic throughout.
"""

from functools import cache
from itertools import product
from random import Random
from typing import NamedTuple

SUITES = ("single", "double", "triple", "spread")


class Site(NamedTuple):
    output_limit: int
    revenue: int
    usage: tuple[int, ...]
    upgrades: tuple[tuple[int, int], ...]


class Case(NamedTuple):
    limits: tuple[int, ...]
    sites: tuple[Site, ...]


def generate(seed, suite):
    family = 1 + SUITES.index(suite)
    resources = min(family, 3)
    rng = Random(seed + 5003 * family)
    # Large, independent coefficients can expand the joint capacity
    # table even though the number of local decisions stays small.
    budget, weight = ((43, 78), 9) if suite == "spread" else ((10, 21), 3)
    count = rng.randint(4, 6)
    return Case(
        tuple(rng.randint(*budget) for _ in range(resources)),
        tuple(
            Site(
                rng.randint(8, 13),
                rng.randint(4, 14),
                tuple(rng.randint(1, weight) for _ in range(resources)),
                tuple(
                    (rng.randint(1, 5), rng.randint(1, 22))
                    for _ in range(count + rng.randint(0, 1))
                ),
            )
            for _ in range(count)
        ),
    )


def production(site):
    """Minimum net cost of each attainable output at one site."""
    offers = {}
    for selected in product((False, True), repeat=len(site.upgrades)):
        capacity = price = 0
        for on, (delta, fee) in zip(selected, site.upgrades):
            if on:
                capacity += delta
                price += fee
        for q in range(min(capacity, site.output_limit) + 1):
            cost = price - q * site.revenue
            if q not in offers or cost < offers[q]:
                offers[q] = cost
    return sorted(offers.items())


def optimum(case):
    choices = [production(site) for site in case.sites]

    @cache
    def best(i, remaining):
        if i == len(choices):
            return 0
        value = 0
        for q, price in choices[i]:
            rest = tuple(r - w * q for r, w in zip(remaining, case.sites[i].usage))
            if min(rest) < 0:
                break
            value = min(value, price + best(i + 1, rest))
        return value

    return best(0, case.limits)


def mps(case):
    lines = ["NAME limits", "ROWS", " N obj"]
    lines.extend(f" L site{i}" for i in range(len(case.sites)))
    lines.extend(f" L total{r}" for r in range(len(case.limits)))
    lines.extend(["COLUMNS", "    MK1 'MARKER' 'INTORG'"])
    bounds = []
    for i, site in enumerate(case.sites):
        lines.append(f"    x{i} obj {-site.revenue} site{i} 1")
        lines.extend(f"    x{i} total{r} {w}" for r, w in enumerate(site.usage))
        bounds.append(f" UP lim x{i} {site.output_limit}")
        for j, (delta, fee) in enumerate(site.upgrades):
            lines.append(f"    y{i}_{j} obj {fee} site{i} {-delta}")
            bounds.append(f" BV lim y{i}_{j}")
    lines.extend(["    MK2 'MARKER' 'INTEND'", "RHS"])
    lines.extend(f"    b total{r} {k}" for r, k in enumerate(case.limits))
    return "\n".join([*lines, "BOUNDS", *bounds, "ENDATA", ""])
