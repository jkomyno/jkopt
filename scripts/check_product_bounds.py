# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check MILP bounds against exact optima with shared continuous factors.

Each bit controls one or two products. Losses depend affinely on the
factors when the bits are fixed. The objective includes the sum of the k
largest positive losses, expressed with one threshold and individual slacks.
The small panel enumerates assignments. The larger one enumerates vertices
in a different space and minimizes over bits by sorting.
"""

import argparse
import csv
import sys
from fractions import Fraction
from itertools import accumulate, combinations
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from typing import NamedTuple

# Intercept, u coefficient, v coefficient.
Plane = tuple[int, int, int]


class Switch(NamedTuple):
    cost: Plane
    losses: list[tuple[Plane, Plane]]


class Case(NamedTuple):
    caps: tuple[int, int]
    threshold_cost: int
    cost: Plane
    switches: list[Switch]
    budgets: list[tuple[list[int], int]]


def vertices(lines):
    """Intersect a + b*x + c*y = 0 lines using integer coordinates."""
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        div = b * f - c * e
        if not div:
            continue
        x, y = c * d - a * f, a * e - b * d
        yield (x, y, div) if div > 0 else (-x, -y, -div)


def fixed(planes, total, caps, k):
    """A fixed switch pattern has a piecewise linear objective on a box.

    The k largest losses can change only at ties or zeros. Their sum
    is affine on each resulting polygon, so a vertex minimizes it there.
    """
    lines = [(0, 1, 0), (-caps[0], 1, 0), (0, 0, 1), (-caps[1], 0, 1)]
    for f, g in combinations([*planes, (0, 0, 0)], 2):
        lines.append(tuple(a - b for a, b in zip(f, g, strict=True)))
    best = None
    for x, y, div in vertices(lines):
        if not (0 <= x <= caps[0] * div and 0 <= y <= caps[1] * div):
            continue
        cost = total[0] * div + total[1] * x + total[2] * y
        losses = sorted((a * div + b * x + c * y for a, b, c in planes), reverse=True)
        cost += sum(max(0, t) for t in losses[:k])
        if best is None or cost * best.denominator < best.numerator * div:
            best = Fraction(cost, div)
    return best


def exhaustive(problem):
    caps, k, base, switches, budgets = problem
    best = None
    for mask in range(1 << len(switches)):
        if any(
            sum(w for i, w in enumerate(weights) if mask >> i & 1) > rhs
            for weights, rhs in budgets
        ):
            continue
        total = list(base)
        planes = []
        for i, s in enumerate(switches):
            on = mask >> i & 1
            if on:
                total = [a + b for a, b in zip(total, s.cost, strict=True)]
            planes.extend(choice[on] for choice in s.losses)
        obj = fixed(planes, total, caps, k)
        if best is None or obj < best:
            best = obj
    if best is None:
        raise ValueError("infeasible switch constraints")
    return best


def small(seed, count, dims, opposite=False):
    rng = Random(seed)
    caps = rng.randint(3, 14), rng.randint(2, 12) if dims == 2 else 0

    def slopes():
        a = rng.randint(-6, 6)
        b = rng.randint(-6, 6) if dims == 2 else 0
        return (a, -a if opposite and dims == 2 else b)

    k = rng.randint(1, count)
    base = (0, *slopes())
    switches = []
    for i in range(count):
        cost = (rng.randint(-16, 18), *slopes())
        losses = []
        for _ in range(1 + int(i % 3 == 0)):
            off = (rng.randint(-12, 19), *slopes())
            on = (off[0] + rng.choice([-9, -5, 2, 7]), *slopes())
            losses.append((off, on))
        switches.append(Switch(cost, losses))
    witness = [rng.randint(0, 1) for _ in range(count)]
    budgets = []
    for sign in (-1, 1):
        col = [sign * rng.randint(1, 10) for _ in range(count)]
        rhs = sum(c * t for c, t in zip(col, witness, strict=True)) + rng.randint(0, 3)
        budgets.append((col, rhs))
    return Case(caps, k, base, switches, budgets)


def overlapping(seed, count, dims):
    """Put switches inside, outside and in both quotas with arbitrary slopes."""
    rng = Random(seed)
    p = small(seed, count, dims)
    membership = [i % 4 for i in range(count)]
    rng.shuffle(membership)
    bits = [rng.randint(0, 1) for _ in range(count)]
    budgets = []
    for j in range(2):
        sign = -1 if seed & (1 << j) else 1
        col = [sign if m & (1 << j) else 0 for m in membership]
        rhs = sum(c * t for c, t in zip(col, bits, strict=True))
        budgets.append((col, rhs))
    return p._replace(budgets=budgets)


def grouped(seed, count):
    """Require a minimum number of switches and limit a random subgroup."""
    rng = Random(seed)
    caps = rng.randint(9, 43), rng.randint(7, 38)
    k = rng.randint(max(1, count // 5), count * 2 // 3)
    slopes = range(-11, 12)

    def cost(offset):
        a = rng.choice(slopes)
        return offset, a, rng.randint(0, 4) - a

    def loss(offset):
        a = rng.choice(slopes)
        return offset, a, -a

    switches = []
    for _ in range(count):
        off = loss(rng.randint(-21, 32))
        on = loss(off[0] + rng.choice([-17, -11, -4, 6, 9, 15]))
        switches.append(Switch(cost(rng.randint(-20, 30)), [(off, on)]))
    limited = [int(i < count // 2) for i in range(count)]
    rng.shuffle(limited)
    budgets = [([-1] * count, -(count // 2)), (limited, count // 4)]
    return Case(caps, k, cost(0), switches, budgets)


def sorted_optimum(problem):
    """Enumerate (u-v, threshold) intersections, including all box boundaries.

    Every loss depends on the difference. Increasing u and v together
    cannot reduce the cost. At a fixed difference and threshold we can
    sort the incremental costs in each group and try each allowed count.
    """
    caps, k, base, switches, ((all_bits, lower), (group, upper)) = problem
    if not (all(w == -1 for w in all_bits) and set(group) <= {0, 1}):
        raise ValueError("expected count and subgroup budgets")
    if any(b + c < 0 for _, b, c in [base, *(s.cost for s in switches)]):
        raise ValueError("negative joint slope")
    lines = [(caps[1], 1, 0), (0, 1, 0), (-caps[0], 1, 0), (0, 0, 1)]
    for s in switches:
        for pair in s.losses:
            for a, b, c in pair:
                if b != -c:
                    raise ValueError("loss depends on the sum")
                lines.append((a, b, -1))

    best = None
    for d, t, scale in vertices(lines):
        if t < 0 or d < -caps[1] * scale or d > caps[0] * scale:
            continue

        def value(term, d=d, scale=scale):
            a, b, c = term
            return a * scale + b * max(d, 0) + c * max(-d, 0)

        fixed_cost = value(base) + k * t
        changes = ([], [])
        for g, s in zip(group, switches, strict=True):
            off = sum(max(0, value(loss) - t) for loss, _ in s.losses)
            on = sum(max(0, value(loss) - t) for _, loss in s.losses)
            fixed_cost += off
            changes[g].append(value(s.cost) + on - off)
        free, limited = (list(accumulate(sorted(q), initial=0)) for q in changes)
        # With at least j unrestricted switches, any longer prefix is legal.
        for j in range(len(free) - 2, -1, -1):
            free[j] = min(free[j], free[j + 1])
        for chosen, cost in enumerate(limited[: upper + 1]):
            required = max(0, -lower - chosen)
            if required < len(free):
                candidate = fixed_cost + cost + free[required]
                if (
                    best is None
                    or candidate * best.denominator < best.numerator * scale
                ):
                    best = Fraction(candidate, scale)
    if best is None:
        raise ValueError("infeasible grouped model")
    return best


def rescale(problem, units, scale):
    """Change factor units and multiply every loss and price by scale.

    Replacing (u, v) by (units[0]*u, units[1]*v) gives a bijection of
    feasible points. Threshold and slack coordinates scale with the cost.
    """

    def plane(values):
        a, b, c = values
        return scale * a, scale * b / units[0], scale * c / units[1]

    return problem._replace(
        caps=tuple(x * y for x, y in zip(problem.caps, units, strict=True)),
        cost=plane(problem.cost),
        switches=[
            Switch(plane(s.cost), [(plane(off), plane(on)) for off, on in s.losses])
            for s in problem.switches
        ],
    )


def mps(problem, order=None):
    caps, threshold, base, variables, constraints = problem
    letters = "uv" if caps[1] else "u"
    bits = [f"b{i}" for i in range(len(variables))]
    objective = {"t": threshold}
    columns = {name: {} for name in [*letters, "t", *bits]}
    rows = {}

    def row(name, sense, rhs, terms):
        rows[name] = sense, rhs
        for key, z in terms.items():
            if z:
                columns.setdefault(key, {})[name] = z

    for j, key in enumerate(letters):
        objective[key] = base[j + 1]
    for i, (add, losses) in enumerate(variables):
        bit = bits[i]
        objective[bit] = add[0]
        for j, key in enumerate(letters):
            z = f"{key}{i}"
            objective[z] = add[j + 1]
            cap = caps[j]
            row(f"p{z}", "L", 0, {z: 1, bit: -cap})
            row(f"q{z}", "L", 0, {z: 1, key: -1})
            row(f"r{z}", "L", cap, {key: 1, z: -1, bit: cap})
        for index, (off, on) in enumerate(losses):
            slack = f"s{i}_{index}"
            objective[slack] = 1
            terms = {"t": 1, slack: 1, bit: off[0] - on[0]}
            for j, key in enumerate(letters):
                terms[key] = -off[j + 1]
                terms[f"{key}{i}"] = off[j + 1] - on[j + 1]
            row(f"h{i}_{index}", "G", off[0], terms)
    for i, (weight, rhs) in enumerate(constraints):
        row(f"c{i}", "L", rhs, dict(zip(bits, weight, strict=True)))
    if base[0]:
        raise ValueError("unexpected constant cost")
    for c, v in objective.items():
        if v:
            columns[c]["obj"] = v
    order_rows = list(rows)
    order_columns = list(columns)
    if order == "reverse":
        order_rows.reverse()
        order_columns.reverse()
    elif order is not None:
        rng = Random(order)
        rng.shuffle(order_rows)
        rng.shuffle(order_columns)
    lines = [
        "NAME shortfall",
        "ROWS",
        " N obj",
        *(f" {rows[r][0]} {r}" for r in order_rows),
        "COLUMNS",
    ]
    for c in order_columns:
        lines.extend(f"    {c} {r} {v}" for r, v in columns[c].items())
    lines.extend(
        [
            "RHS",
            *(f"    rhs {r} {rows[r][1]}" for r in order_rows),
            "BOUNDS",
            *(f" BV bnd {b}" for b in bits),
            "ENDATA",
        ]
    )
    return "\n".join(lines) + "\n"


def cases(suite, seed, count):
    for i in range(count):
        if suite == "small":
            p = small(seed + i, i // 4 % 6 + 3, i % 2 + 1, i % 4 == 3)
            yield seed + i, p, exhaustive(p)
        elif suite == "overlap":
            p = overlapping(seed + i, i // 8 % 5 + 4, i // 4 % 2 + 1)
            yield seed + i, p, exhaustive(p)
        elif suite == "dyadic":
            p = small(seed + i, i % 6 + 3, 2)
            rng = Random(seed + i)
            units = tuple(2.0 ** rng.randint(-6, 6) for _ in range(2))
            scale = 2.0 ** rng.randint(-5, -1)
            yield seed + i, rescale(p, units, scale), exhaustive(p) * Fraction(scale)
        else:
            p = grouped(seed + i, (16, 24, 32, 48, 64)[i % 5])
            yield seed + i, p, sorted_optimum(p)


def main():
    from compare_miplib import solve_checked

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path, nargs="+")
    parser.add_argument(
        "--suite", choices=["small", "overlap", "dyadic", "grouped"], default="small"
    )
    parser.add_argument("--seed", type=int, default=472010)
    parser.add_argument("--count", type=int, default=24)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--orders", nargs="+", default=["original", "reverse"])
    parser.add_argument("--nodes", type=int, nargs="+", default=[1, 100000])
    opts = parser.parse_args()
    if min(opts.count, opts.rounds, *opts.nodes) < 1:
        parser.error("counts, rounds and node limits must be positive")
    builds = [p.resolve() for p in opts.binaries]
    orders = []
    for label in opts.orders:
        if label == "original":
            orders.append(None)
        elif label == "reverse":
            orders.append(label)
        else:
            try:
                orders.append(int(label))
            except ValueError:
                parser.error("orders must be original, reverse or an integer seed")

    fields = [
        "suite",
        "seed",
        "size",
        "axes",
        "order",
        "node_limit",
        "round",
        "position",
        "build",
        "exact",
        "status",
        "objective",
        "bound",
        "gap",
        "nodes",
        "iterations",
        "first_incumbent_s",
        "solve_s",
        "wall_s",
        "peak_mib",
        "residual",
        "root_bound",
        "strengthened_bound",
        "verified",
        "accepted",
        "check",
    ]
    out = csv.DictWriter(
        sys.stdout,
        fields,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
        restval="-",
    )
    out.writeheader()
    errors = 0
    for seed, case, exact in cases(opts.suite, opts.seed, opts.count):
        reference = {
            "status": "opt",
            "objective": format(float(exact), ".17g"),
            "original": mps(case),
        }
        for label, order in zip(opts.orders, orders, strict=True):
            text = mps(case, order)
            for nodes in opts.nodes:
                for repeat in range(opts.rounds):
                    with TemporaryDirectory() as work:
                        path = Path(work) / "shortfall.mps"
                        path.write_text(text)
                        for pos in range(len(builds)):
                            index = (pos + seed + repeat) % len(builds)
                            point = path.with_name(f"point{index}.tsv")
                            result = solve_checked(
                                builds[index], path, reference, nodes, point
                            )
                            errors += bool(result["check"])
                            result.update(
                                suite=opts.suite,
                                seed=seed,
                                size=len(case.switches),
                                axes=1 + int(case.caps[1] > 0),
                                order=label,
                                node_limit=nodes,
                                round=repeat + 1,
                                position=pos + 1,
                                build=index,
                                exact=str(exact),
                                check=result["check"] or "-",
                            )
                            out.writerow(result)
                            sys.stdout.flush()
    if errors:
        raise SystemExit(f"{errors} failed claims")


if __name__ == "__main__":
    main()
