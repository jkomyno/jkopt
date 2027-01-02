# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Choose production rates under changing ramp limits and equipment conflicts."""

from functools import lru_cache
from itertools import product
from math import lcm
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("growth", "decline", "linked", "varying", "standby", "staggered")
PERMITS = {"season": "growth", "gap": "decline", "crossing": "linked", "return": "standby"}


class Option(NamedTuple):
    amount: int
    reward: int
    incoming: int = 0
    outgoing: int = 0
    permit: int = 0


class Period(NamedTuple):
    groups: tuple[tuple[Option, ...], ...]
    cap: int
    now: int
    previous: int
    offset: int
    unit: int = 1


def generate(seed, suite):
    scope = suite if suite in PERMITS else None
    suite = PERMITS.get(suite, suite)
    if suite not in SUITES:
        raise ValueError(f"unknown ramp suite {suite}")
    rng = Random(seed)
    linked = suite in ("linked", "standby", "staggered")
    start = rng.randint(55, 116)
    periods = []
    count = rng.randint(4 if scope else 3, 6)
    for t in range(count):
        now, prev = rng.choice(((3, 2), (5, 4), (7, 6)))
        if suite == "growth" or (suite not in ("decline", "linked") and rng.randrange(2)):
            now, prev = prev, now
        offset = rng.randint(0, 7) * now + rng.randrange(now)
        if t:
            start = (prev * start + offset) // now
        limit = start if not t else start + rng.randint(2, 39)
        groups = []
        unit = rng.randint(55, 147)
        for k in range(rng.randint(5, 9)):
            options = []
            for j in range(rng.randint(2, 4)):
                size = rng.randint(2, 9) * max(1, start // 21) + rng.randrange(4)
                value = size * (unit + rng.randint(-27, 24)) + rng.randint(-30, 30)
                left = 1 << (j % 2) if linked and k == 0 and t else 0
                right = 1 << (j % 2) if linked and k == 1 and t + 1 < count else 0
                # Each permit occurs in just one group per period.
                # Some disappear for several periods before returning.
                permit = 0
                if k == 2 and (scope == "season" or (scope == "gap" and t in (0, count - 1))):
                    permit = 1
                elif scope == "crossing" and ((k == 2 and t < count - 1) or (k == 3 and t)):
                    permit = k - 1
                elif scope == "return" and k in (2, 3) and t in (0, k - 1, count - 1):
                    permit = k - 1
                if permit and j < 2:
                    value += 30 * unit
                else:
                    permit = 0
                options.append(Option(size, value, left, right, permit))
            if suite == "standby" and rng.randrange(2):
                options.append(Option(0, rng.randint(1, 150)))
            groups.append(tuple(options))
        if suite == "staggered":
            rng.shuffle(groups)
        periods.append(Period(tuple(groups), limit, now, prev, offset))
    return tuple(periods)


@lru_cache(maxsize=32)
def local(period):
    """Enumerate one period by output and the two shared equipment states."""
    table = {(0, 0, 0): 0}
    for group in period.groups:
        result = table.copy()  # A group can also be idle.
        for (total, left, right), score in table.items():
            for option in group:
                q = total + option.amount
                if q > period.cap:
                    continue
                key = q, left | option.incoming, right | option.outgoing
                result[key] = max(result.get(key, 0), score + option.reward)
        table = result
    return table


def optimum(periods):
    """Enumerate which period may use each permit, even if it stays unused."""
    owners = {}
    for t, period in enumerate(periods):
        for group in period.groups:
            for option in group:
                if option.permit:
                    owners.setdefault(option.permit, set()).add(t)
    if not owners:
        return schedule(periods)

    def allocate(assignment):
        when = dict(zip(owners, assignment, strict=True))
        return tuple(
            period._replace(groups=tuple(
                tuple(o for o in group if not o.permit or when[o.permit] == t)
                for group in period.groups
            ))
            for t, period in enumerate(periods)
        )

    return min(schedule(allocate(choice)) for choice in product(*owners.values()))


def schedule(periods):
    """Integer dynamic program over the previous output and shared equipment."""
    states = {(0, 0): 0}
    for t, period in enumerate(periods):
        # For an output q, any compatible predecessor at or above the
        # required output is feasible. A suffix maximum covers them all.
        cap = periods[t - 1].cap if t else 0
        values = [[-1] * (cap + 1) for _ in range(3)]
        for (amount, right), score in states.items():
            for left, prices in enumerate(values):
                if not left & right:
                    prices[amount] = max(prices[amount], score)
        for prices in values:
            for k in reversed(range(cap)):
                prices[k] = max(prices[k], prices[k + 1])

        states = {}
        for (amount, left, right), reward in local(period).items():
            minimum = 0
            if t:
                need = period.now * amount - period.offset
                minimum = max(0, -(-need // period.previous))
            if minimum <= cap and values[left][minimum] >= 0:
                key = amount, right
                states[key] = max(states.get(key, 0), values[left][minimum] + reward)
    return -max(states.values())


def scaled(periods, seed):
    """Report consecutive periods in different units, keeping the oracle in batches."""
    units = Random(seed).sample((12, 125, 360, 512, 1000, 3600, 5280, 10000), len(periods))
    return tuple(p._replace(unit=u) for p, u in zip(periods, units, strict=True))


def mps(periods, order=None):
    rows, cols, bounds = {}, {}, {}
    for t, period in enumerate(periods):
        load, total, ramp = f"q{t}", f"total{t}", f"ramp{t}"
        rows[total] = ("E", 0)
        cols[load] = {total: 1}
        bounds[load] = period.cap * period.unit
        if t:
            previous = periods[t - 1].unit
            multiple = lcm(period.unit, previous)
            rows[ramp] = ("L", period.offset * multiple)
            cols[load][ramp] = period.now * (multiple // period.unit)
            cols[f"q{t - 1}"][ramp] = -period.previous * (multiple // previous)
        for k, group in enumerate(period.groups):
            pick = f"pick{t}_{k}"
            rows[pick] = ("L", 1)
            for j, option in enumerate(group):
                key = f"x{t}_{k}_{j}"
                bounds[key] = None
                entries = {"obj": -option.reward, pick: 1}
                if option.permit:
                    permit = f"permit{option.permit}"
                    rows[permit] = ("L", 1)
                    entries[permit] = 1
                if option.amount:
                    entries[total] = -option.amount * period.unit
                for when, mask in ((t, option.incoming), (t + 1, option.outgoing)):
                    if mask:
                        busy = f"busy{when}_{mask}"
                        rows[busy] = ("L", 1)
                        entries[busy] = 1
                cols[key] = entries
    return binary_mps("rates", rows, cols, bounds, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 864522)
    run_panel(
        opts, seeded_panel(generate, optimum), mps, lambda case: {"periods": len(case)}
    )
