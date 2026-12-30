"""Two nonuniform budgets on binary switches with shared continuous factors."""

from fractions import Fraction
from random import Random

from check_product_bounds import grouped, joint_prices, mps

__all__ = ["SUITES", "generate", "mps", "optimum"]

SUITES = ("trade", "signed", "paired")


def generate(seed, suite, size=None):
    if suite not in SUITES:
        raise ValueError(f"unknown weighted product suite {suite}")
    n = size if size is not None else 9 + seed % 6
    model = grouped(seed, n)
    rng = Random(seed + 1)
    bits = [rng.randrange(2) for _ in range(n)]
    budgets = []
    for sign in (-1, 1):
        weights = [
            rng.randint(1, 13) * (rng.choice([-1, 1]) if suite == "signed" else sign)
            for _ in bits
        ]
        limit = sum(a * b for a, b in zip(weights, bits, strict=True))
        budgets.append((weights, limit + rng.randint(0, 2)))
    if suite == "paired":
        for switch in model.switches:
            a, b, c = switch.losses[0][0]
            slope = rng.randint(-9, 9)
            switch.losses.append(
                ((a + 2, -b, -c), (rng.randint(-19, 22), slope, -slope))
            )
    return model._replace(budgets=budgets)


def subset_totals(values):
    totals = [0]
    for v in values:
        totals.extend([a + v for a in totals])
    return totals


def optimum(model):
    """Enumerate feasible masks once, then price the two halves separately."""
    n = len(model.switches)
    (first, u), (second, v) = model.budgets
    middle = n // 2
    mask = (1 << middle) - 1
    patterns = [
        (i & mask, i >> middle)
        for i, (a, b) in enumerate(
            zip(subset_totals(first), subset_totals(second), strict=True)
        )
        if a <= u and b <= v
    ]
    if not patterns:
        raise ValueError("infeasible switch constraints")
    best = None
    for base, prices, scale in joint_prices(model):
        left = subset_totals(prices[:middle])
        right = subset_totals(prices[middle:])
        candidate = base + min(left[i] + right[j] for i, j in patterns)
        if best is None or candidate * best.denominator < best.numerator * scale:
            best = Fraction(candidate, scale)
    if best is None:
        raise ValueError("no price vertices")
    return best
