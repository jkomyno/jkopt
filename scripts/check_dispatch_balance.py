"""Recompute the cost of each load-price change with binary64 inputs as fractions."""

import math
from fractions import Fraction
from functools import lru_cache

from check_dispatch_prices import exact, fields

STEPS = 6


def check_hour(unit, record):
    """Minimize the original quadratic at the same two ramp multipliers."""
    width, low, fixed, linear, square, rise, fall, _, _, *offsets = unit
    lo, hi, market, old, new, price, base, *deltas = map(exact, record)
    effective = market + new - old
    if not 0 <= lo <= hi <= width or price < effective:
        raise ValueError("invalid output bounds or effective price")
    curvature = square / exact(math.sqrt(2)) ** 2
    margin = math.inf
    for offset, delta in [(0, 0), *zip(offsets, deltas, strict=True)]:
        shifted = effective + offset
        slope = linear - shifted * width
        w = max(lo / width, min(hi / width, -slope / (2 * curvature)))
        minimum = fixed - shifted * low + slope * w + curvature * w**2
        if minimum < base + delta:
            raise ValueError("shifted cost exceeds the exact hourly minimum")
        margin = min(margin, minimum - base - delta)
    # The outgoing ramp is priced once, at the next period.
    penalty = max(old * exact(math.nextafter(float(rise), math.inf)), -old * fall)
    return base - penalty, margin, old, new


def replay(stream):
    """Check all active hours, shared ramp endpoints and original interval bounds."""
    cached = lru_cache(maxsize=16384)(check_hour)
    masks = runs = ramped = periods = remaining = 0
    run_margin = price_margin = math.inf
    lines = iter(stream)
    for line in lines:
        if line.startswith("unit "):
            if remaining:
                raise ValueError("incomplete mask")
            mask, *data = fields(iter([line]), "unit", 10 + STEPS)
            remaining = int(mask)
            unit = tuple(map(exact, data))
            width, low, _, _, square, rise, fall, fee, initial, *_ = unit
            if (
                not 0 <= remaining < 1 << 64
                or min(width, square) <= 0
                or min(low, rise, fall, fee) < 0
                or initial not in (0, 1)
            ):
                raise ValueError("invalid generator or mask")
            masks += 1
            previous_end = -1
            continue

        if not remaining:
            raise ValueError("run outside mask")
        first, last, ramp, bound = fields(iter([line]), "run", 4)
        start, end = int(first), int(last)
        if not previous_end < start < end <= 64 or ramp not in ("0", "1"):
            raise ValueError("invalid or overlapping runs")
        previous_end = end
        runs += 1
        ramped += int(ramp)
        value = Fraction() if start == 0 and initial else fee
        previous = Fraction()
        for hour in range(start, end):
            t, *data = fields(lines, "t", 8 + STEPS)
            if int(t) != hour or not remaining & (1 << hour):
                raise ValueError("run disagrees with active mask")
            remaining ^= 1 << hour
            cost, margin, old, new = cached(unit, tuple(data))
            if previous != old or (ramp == "0" and new):
                raise ValueError("inconsistent ramp multipliers")
            previous = new
            value += cost
            periods += 1
            price_margin = min(price_margin, margin)
        if previous or value < exact(bound):
            raise ValueError("invalid boundary multiplier or overstated interval bound")
        run_margin = min(run_margin, value - exact(bound))

    if remaining or not periods:
        raise ValueError("incomplete or empty balance trace")
    return {
        "masks": masks,
        "runs": runs,
        "ramped": ramped,
        "periods": periods,
        "shifted": periods * STEPS,
        "min_run_margin": float(run_margin),
        "min_price_margin": float(price_margin),
    }
