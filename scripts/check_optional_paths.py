"""Generate optional precedence constraints with independent reference costs.

For a fixed clock vector, all compatible cost-free switches can be
enabled simultaneously. The small networks enumerate those vectors.
The reservation cases use earliest completion times for each subset.
Integer lags admit integral clock values after choosing the switches.
Fractional cases scale every clock by the same exact dyadic unit.
"""

from itertools import combinations, product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

NETWORKS = ("precedence", "thresholds", "shared")
RESERVATIONS = ("studio", "weighted", "rotations")
REFLECTED = (
    "precedence", "thresholds", "shared", "weighted", "setup-weighted",
    "relative-shared", "fractional-rotations", "shifted-weighted",
)
PANELS = {
    "signed-clocks": tuple(f"reflected-{s}" for s in REFLECTED),
    "optional-paths": NETWORKS,
    "reservations": RESERVATIONS,
    "large-reservations": tuple(f"large-{s}" for s in RESERVATIONS),
    "dense-reservations": tuple(f"dense-{s}" for s in RESERVATIONS),
    "shifted-reservations": tuple(f"shifted-{s}" for s in RESERVATIONS),
    "fractional-paths": tuple(f"fractional-{s}" for s in NETWORKS + RESERVATIONS),
    "relative-paths": tuple(f"relative-{s}" for s in NETWORKS),
    "setup-reservations": tuple(f"setup-{s}" for s in RESERVATIONS),
}


class Case(NamedTuple):
    seed: int
    costs: tuple[int, ...]
    windows: list[tuple[int, int]]
    groups: list[tuple[int, tuple[tuple[int, int, int], ...]]]
    durations: list[list[int]]
    integral: bool
    unit: float
    shifts: list[int]
    relative: bool
    locations: list[list[int]]
    reflected: int = 0


def generate(seed, suite):
    if not any(suite in names for names in PANELS.values()):
        raise ValueError(f"unknown optional path suite {suite}")
    if suite.startswith("reflected-"):
        base = generate(seed, suite.removeprefix("reflected-"))
        # Reflect a nonempty proper subset. The reference stays in
        # physical time, independently of the serialized coordinates.
        mask = Random(seed + 4817).randint(1, (1 << len(base.windows)) - 2)
        return base._replace(reflected=mask)
    variant, _, suite = suite.rpartition("-")
    rng = Random(seed)
    locations = []
    windows = []
    groups = []
    durations = []
    if suite in NETWORKS:
        count = rng.randint(5, 9)
        size = rng.randint(4, 6)
        for _ in range(size):
            start = rng.randint(-3, 1)
            windows.append((start, start + rng.randint(2, 3)))

        def arc():
            u, v = rng.sample(range(size), 2)
            lag = rng.randint(windows[v][0] - windows[u][1] + 1, windows[v][1] - windows[u][0] + 1)
            return u, v, lag

        pool = tuple(dict.fromkeys(arc() for _ in range(size * 3)))
        for i in range(3 * count):
            width = 1 if suite == "precedence" else rng.randint(1, 4)
            items = [i] if i < count else rng.sample(range(count), rng.randint(1, 3))
            options = pool if suite == "shared" else tuple(arc() for _ in range(width))
            group = tuple(rng.sample(options, min(width, len(options))))
            groups.append((sum(1 << j for j in items), tuple(dict.fromkeys(group))))
        integral = suite == "thresholds"
    else:
        # A booking can request time on two or three different days.
        # The same subset must fit on every day, in any order.
        dense = variant in ("dense", "shifted")
        if dense:
            count = rng.randint(11, 15)
        elif variant == "large":
            count = rng.randint(14, 17)
        else:
            count = rng.randint(7, 11)
        days = rng.randint(2, 3) if suite == "rotations" else 1
        for day in range(days):
            duration = [rng.randint(1, 5) for _ in range(count)]
            durations.append(duration)
            if variant == "large":
                horizon = rng.randint(16, 29)
            else:
                horizon = rng.randint(11 if dense else 12, 21)
            for length in duration:
                if dense:
                    release = rng.randint(0, 3)
                    latest = horizon - length - rng.randint(0, 3)
                else:
                    release = rng.randint(0, horizon - length)
                    latest = rng.randint(release, horizon - length)
                windows.append((release, latest))
            if variant == "setup":
                locations.append([rng.randrange(5) for _ in duration])
            for a, b in combinations(range(count), 2):
                u, v = day * count + a, day * count + b
                forward, reverse = duration[a], duration[b]
                if locations:
                    delta = locations[day][b] - locations[day][a]
                    forward += abs(delta) + max(0, delta)
                    reverse += abs(delta) + max(0, -delta)
                alternatives = ((u, v, forward), (v, u, reverse))
                groups.append(((1 << a) | (1 << b), alternatives))
        integral = suite == "weighted"

    costs = tuple(
        -1 if suite == "studio" else rng.choice((-1, 1)) * rng.randint(1, 25)
        for _ in range(count)
    )
    unit = 1
    if variant == "fractional":
        integral = False
        unit = rng.choice((0.125, 0.5, 0.75, 0.03125))
    shifts = [rng.randint(-19, 23) if variant == "shifted" else 0 for _ in windows]
    return Case(
        seed, costs, windows, groups, durations, integral, unit, shifts,
        variant == "relative", locations,
    )


def feasible_starts(windows, durations):
    """Minimum finish over all choices of the last booking in a subset."""
    finish = [None] * (1 << len(windows))
    finish[0] = 0
    for mask in range(1, len(finish)):
        left = mask
        while left:
            bit = left & -left
            left ^= bit
            last = bit.bit_length() - 1
            prev = finish[mask ^ bit]
            release, latest = windows[last]
            if prev is None or prev > latest:
                continue
            end = max(release, prev) + durations[last]
            if finish[mask] is None or end < finish[mask]:
                finish[mask] = end
    return {i for i, t in enumerate(finish) if t is not None}


def with_travel(windows, durations, locations):
    """Keep the earliest finish for each subset and last location.

    The directed travel times satisfy the triangle inequality. Fitting
    consecutive bookings therefore separates all the other pairs.
    """
    finish = [{} for _ in range(1 << len(windows))]
    finish[0][None] = 0
    for mask, ends in enumerate(finish):
        for j, (lo, hi) in enumerate(windows):
            if mask >> j & 1:
                continue
            city = locations[j]
            target = finish[mask | 1 << j]
            for previous, end in ends.items():
                distance = city - previous if previous is not None else 0
                arrival = end + max(2 * distance, -distance)
                if arrival <= hi:
                    done = max(arrival, lo) + durations[j]
                    target[city] = min(done, target.get(city, done))
    return {i for i, t in enumerate(finish) if t}


def networks(case):
    # Bit i represents the selection i. A failed group excludes
    # every superset of its required rewards at these coordinates.
    count = 1 << len(case.costs)
    all_sets = (1 << count) - 1
    allowed = {
        mask: sum(1 << i for i in range(count) if i & mask != mask)
        for mask in {mask for mask, _ in case.groups}
    }
    possible = 0
    for t in product(*(range(a, b + 1) for a, b in case.windows)):
        live = all_sets
        for mask, options in case.groups:
            if not any(t[v] - t[u] >= w for u, v, w in options):
                live &= allowed[mask]
        possible |= live
        if possible == all_sets:
            break
    return {i for i in range(count) if possible >> i & 1}


def optimum(case):
    if case.durations:
        n = len(case.costs)
        feasible = None
        for d, durations in enumerate(case.durations):
            windows = case.windows[d * n:(d + 1) * n]
            if case.locations:
                daily = with_travel(windows, durations, case.locations[d])
            else:
                daily = feasible_starts(windows, durations)
            feasible = daily if feasible is None else feasible & daily
    else:
        feasible = networks(case)

    fixed = sum(c for c in case.costs if c > 0)
    return fixed - max(
        sum(abs(c) for i, c in enumerate(case.costs) if mask >> i & 1)
        for mask in feasible
    )


def mps(case, order=None):
    rng = Random(case.seed)
    rows, columns, bounds, gates = {}, {}, {}, {}
    lower = []
    for j, c in enumerate(case.costs):
        name = f"b{j}"
        bounds[name] = None
        columns[name] = {"obj": c}
    for j, (lo, hi) in enumerate(case.windows):
        lo += case.shifts[j]
        hi += case.shifts[j]
        name = f"t{j}"
        if case.relative:
            lo, hi = 0, 1000
        if case.reflected >> j & 1:
            lo, hi = -hi, -lo
        columns[name] = {"obj": 0}
        bounds[name] = (lo, hi) if case.integral else hi * case.unit
        if lo and not case.integral:
            lower.append(f" LO bnd {name} {lo * case.unit}\n")

    def row(coeff, rhs):
        name = f"r{len(rows)}"
        scale = rng.choice((-3, -1, 1, 2, 5))
        rows[name] = ("G" if scale > 0 else "L", rhs * scale)
        for col, value in coeff.items():
            columns[col][name] = value * scale

    if case.relative:
        # Keep the absolute box loose. A common origin of 50 works
        # for every vector in the original relative windows.
        columns["origin"] = {"obj": 0}
        bounds["origin"] = 1000
        for i, (lo, hi) in enumerate(case.windows):
            row({f"t{i}": 1, "origin": -1}, lo)
            row({f"t{i}": -1, "origin": 1}, -hi)

    for need, options in case.groups:
        literals = {
            f"b{j}": 1 if c > 0 else -1
            for j, c in enumerate(case.costs)
            if need >> j & 1
        }
        for u, v, lag in options:
            key = u, v, lag
            if key not in gates:
                switch = f"a{len(gates)}"
                bounds[switch] = None
                columns[switch] = {}
                sign = rng.choice((-1, 1))
                gates[key] = switch, sign
                off = min(lag - 1, case.windows[v][0] - case.windows[u][1])
                gain = (lag - off) * case.unit
                shift = case.shifts[v] - case.shifts[u]
                row(
                    {f"t{v}": 1, f"t{u}": -1, switch: -sign * gain},
                    ((off if sign > 0 else lag) + shift) * case.unit,
                )
            switch, sign = gates[key]
            literals[switch] = sign
        row(literals, 1 - sum(c < 0 for c in literals.values()))
    for j in range(len(case.windows)):
        if case.reflected >> j & 1:
            terms = columns[f"t{j}"]
            for key, value in terms.items():
                terms[key] = -value
    text = binary_mps("choices", rows, columns, bounds, order)
    return text.replace("ENDATA", "".join(lower) + "ENDATA")
