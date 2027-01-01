# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check when a glass4 rewrite cannot deliver the required binary64 point.

This is a benchmark diagnostic. It never changes a reference, a score or
a solver result. HiGHS reads the MPS files. All deductions
use rationals or outward integer bounds on real variables.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import ceil, floor, gcd, isfinite, lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy
from check_milp_forms import form, inputs, prepare
from report_miplib import TOL, slack

LAYOUTS = (
    ("expanded", 438205),
    ("expanded", 438273),
    ("expanded", 687751),
    ("mixed", 533219),
    ("expanded", 76122779),
)


def require(condition):
    if not condition:
        raise ValueError("model or proof assumptions changed")


def exact(v):
    require(v == int(v))
    return int(v)


def read(path):
    reader = highspy.Highs()
    reader.silent()
    require(
        reader.setOptionValue("large_matrix_value", highspy.kHighsInf)
        == highspy.HighsStatus.kOk
    )
    require(reader.readModel(str(path)) == highspy.HighsStatus.kOk)
    require(reader.ensureRowwise() == highspy.HighsStatus.kOk)
    p = reader.getLp()
    require(p.sense_ == highspy.ObjSense.kMinimize and p.offset_ == 0)
    require(len(set(p.col_names_)) == p.num_col_)
    a = p.a_matrix_
    rows = []
    for i, lo in enumerate(p.row_lower_):
        entries = range(a.start_[i], a.start_[i + 1])
        r = {p.col_names_[a.index_[k]]: Fraction(float(a.value_[k])) for k in entries}
        require(len(entries) == len(r))
        rows.append((r, lo, p.row_upper_[i]))
    return p, rows


def tighten(terms, rhs, lo, hi):
    """Contract a real box with sum(a*x) >= rhs, rounding outwards."""
    room = sum(a * (hi[j] if a > 0 else lo[j]) for j, a in terms) - rhs
    if room < 0:
        return False
    for j, a in terms:
        if a > 0:
            lo[j] = max(lo[j], hi[j] + (-room) // a)
        elif a < 0:
            hi[j] = min(hi[j], lo[j] - room // a)
    return True


def enclose(options, lo, hi):
    """Enclose the union of the surviving alternatives."""
    low = high = None
    for rules in options:
        l, h = lo.copy(), hi.copy()
        if not all(tighten(terms, rhs, l, h) for terms, rhs in rules):
            continue
        if l == lo and h == hi:
            return lo, hi
        if low is None:
            low, high = l, h
        else:
            for j in range(len(lo)):
                low[j] = min(low[j], l[j])
                high[j] = max(high[j], h[j])
            if low == lo and high == hi:
                return lo, hi
    return low, high


def exclude(lo, hi, groups, *, limit=100_000):
    """Cover the box with rejected subboxes. Any unresolved box fails the proof."""
    todo = [(lo, hi)]
    visits = 0
    while todo:
        lo, hi = todo.pop()
        visits += 1
        require(visits <= limit)
        for _ in range(8):
            old = lo, hi
            for options in groups:
                lo, hi = enclose(options, lo, hi)
                if lo is None:
                    break
            if lo is None or old == (lo, hi):
                break
        if lo is None:
            continue
        j = max(range(len(lo)), key=lambda j: hi[j] - lo[j])
        mid = (lo[j] + hi[j]) // 2
        if mid <= lo[j]:
            raise ValueError("unexcluded box")
        # These are continuous coordinates. Include the midpoint on both sides.
        lower, upper = lo.copy(), hi.copy()
        lower[j] = upper[j] = mid
        todo.extend(((lo, upper), (lower, hi)))
    return visits


def placement(original, reference):
    p, rows = read(original)
    require(TOL == 1e-8 and reference == "1200012599.972384")
    require(len(p.integrality_) == p.num_col_)
    bits = set()
    cols = {}
    lo, hi = [], []
    objective = []
    for j, name in enumerate(p.col_names_):
        l, h = p.col_lower_[j], p.col_upper_[j]
        cost = exact(p.col_cost_[j])
        require(l >= 0 and cost >= 0)
        if p.integrality_[j] == highspy.HighsVarType.kInteger:
            require((l, h, cost) == (0, 1, 0))
            bits.add(name)
        elif cost:
            require(p.integrality_[j] == highspy.HighsVarType.kContinuous)
            cols[name] = len(lo)
            objective.append((len(lo), -cost))
            lo.append(floor(l) - 1)
            hi.append(ceil(h) + 1 if isfinite(h) else None)
    # The score admits slack(reference), then check_milp.verify allows the
    # recomputed cost a relative difference of 1e-10. At this reference
    # the latter contributes less than 0.13. Enlarge it to 1e-9 and add
    # another whole unit to cover binary64 conversion and rounding.
    cap = ceil((float(reference) + slack(reference)) * 1.000000001) + 1
    # Give every other variable the full benefit of a negative lower
    # endpoint. Each positive cost is at least one.
    ceiling = cap + sum(a * min(0, lo[j]) for j, a in objective)
    for j, a in objective:
        require(-a >= 1)
        if hi[j] is None:
            hi[j] = ceiling
    groups = []
    faces = defaultdict(list)
    fixed = [(objective, -cap)]
    for row, l, h in rows:
        choices = bits.intersection(row)
        if choices and choices == row.keys():
            require(l == h == 1 and set(row.values()) == {1})
            groups.append(sorted(choices))
            continue
        require(len(choices) <= 1 and isfinite(l))
        # Ignore the restrictions of each inactive switch. Every
        # remaining inequality has a full unit of residual allowance.
        require(row.keys() <= bits | cols.keys())
        terms = [(cols[k], v) for k, v in row.items() if k not in bits]
        if choices:
            bit = next(iter(choices))
            rhs = Fraction(float(l)) - row[bit] - 1
            # Every denominator is a power of two in the parsed input.
            scale = max([rhs.denominator, *(v.denominator for _, v in terms)])
            lhs = [(j, exact(a * scale)) for j, a in terms]
            faces[bit].append((lhs, exact(rhs * scale)))
        else:
            fixed.append(([(j, exact(a)) for j, a in terms], exact(l) - 1))
    for terms, rhs in fixed:
        require(tighten(terms, rhs, lo, hi))
    require(max(hi) <= 1202 and min(lo) >= -1)
    return cols, bits, lo, hi, [[faces[k] for k in g] for g in groups]


def conflict(rows, lower, cols, bits, lo, hi):
    """Derive a disjunction necessary for any accepted binary64 witness."""
    require(0 < TOL < 1)
    by_terms = defaultdict(list)
    for row, b, h in rows:
        if b != h or not isfinite(b):
            continue
        switches = bits.intersection(row)
        rest = set(row) - switches - cols.keys()
        if len(rest) != 1 or len(switches) != 1:
            continue
        y = next(iter(rest))
        if lower[y] < 0 or int(b) != b:
            continue
        if any(v != int(v) for k, v in row.items() if k != y):
            continue

        # z*y + a.x + w*bit = B, with z positive.
        z = abs(Fraction(row[y]))
        s = 1 if row[y] > 0 else -1
        a = tuple(sorted((cols[k], s * int(v)) for k, v in row.items() if k in cols))
        w = s * int(row[next(iter(switches))])
        b = s * exact(b)
        low = b - sum(max(v * hi[j], v * lo[j]) for j, v in a)
        if not a or not z or low - 1 < z:
            continue
        # With the switch off, y >= (low-1)/z. Round this positive
        # lower bound down to a power of two. Every binary64 y in
        # that range is a multiple of the corresponding spacing.
        exponent = ((low - 1) // z).bit_length() - 1
        step = z * Fraction(2) ** (exponent - 52)
        if step <= 4 * Fraction(TOL):
            continue

        # Index a and -a together. If the switch is on, allow for
        # the tolerance on both the equation and the bound y >= 0.
        sign = 1 if a[0][1] > 0 else -1
        key = tuple((j, sign * v) for j, v in a)
        rhs = w - b - ceil((1 + z) * Fraction(TOL))
        by_terms[key].append((sign, b, step, rhs))

    for a, pairs in by_terms.items():
        for (s, b, x, u), (t, d, y, v) in combinations(pairs, 2):
            # Eliminate a.x. With both switches off, the remaining
            # terms are multiples of a common rational spacing.
            grid = Fraction(
                gcd(x.numerator, y.numerator), lcm(x.denominator, y.denominator)
            )
            gap = (s * b - t * d) % grid
            if min(gap, grid - gap) > 2 * Fraction(TOL):
                # One of the switches must be on. Keep the union
                # of the two resulting restrictions.
                return [
                    [([(j, -s * c) for j, c in a], u)],
                    [([(j, -t * c) for j, c in a], v)],
                ]
    raise ValueError("no incompatible slack pair")


def check(layouts=LAYOUTS):
    case, audited = next(pair for pair in inputs("compact") if pair[0]["name"] == "glass4")
    require(case["status"] == audited["status"] == "opt")
    require(case["objective"] == audited["objective"])
    with TemporaryDirectory() as tmp:
        original, _, _ = prepare(case, Path(tmp), "ordered", "original")
        cols, bits, lo, hi, groups = placement(original, case["objective"])
        trials = []
        for style, seed in layouts:
            transformed, changes = form(original, Path(tmp) / "variant.mps", style, seed)
            # Original coordinate values pass through the projection unchanged.
            require(not changes)
            p, rows = read(transformed)
            lower = dict(zip(p.col_names_, p.col_lower_, strict=True))
            trials.extend(conflict(rows, lower, cols, bits, lo, hi))
        # A witness for ANY layout would satisfy the union of the
        # necessary conditions, along with every original placement group.
        return exclude(lo, hi, [trials, *groups])


if __name__ == "__main__":
    print(f"excluded binary64 witnesses on {len(LAYOUTS)} layouts in {check()} boxes")
