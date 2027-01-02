"""Generate and validate equivalent forms of free-format linear MPS inputs."""

import itertools
import math
from decimal import Decimal, localcontext
from fractions import Fraction
from random import Random
from typing import NamedTuple

from mps_order import reorder_columns, reorder_rows


def scaled(value, factor):
    """Preserve both the exact decimal input and its binary64 interpretation."""
    x = Decimal(value.replace("D", "E").replace("d", "e"))
    with localcontext() as context:
        context.prec = len(x.as_tuple().digits) + 10
        y = x * Decimal(factor)
        if (
            not y.is_finite()
            or not math.isfinite(float(y))
            or y / Decimal(factor) != x
            or float(y) != float(x) * factor
            or float(y) / factor != float(x)
        ):
            raise ValueError(f"inexact row scaling of {value} by {factor}")
    return str(y)


def dyadic_only(lines):
    """Exclude rows where odd multipliers can change the binary64 ratios."""
    section = ""
    excluded = set()
    for line in lines:
        words = line.split()
        if not words or line.startswith("*"):
            continue
        if not line[0].isspace():
            section = words[0].upper()
        elif section in ("COLUMNS", "RHS") and words[1].upper() != "'MARKER'":
            for name, value in zip(words[1::2], words[2::2], strict=True):
                if name in excluded:
                    continue
                x = Fraction(value.lower().replace("d", "e"))
                # The largest odd multiplier needs the most bits. Check the
                # endpoints as well to guard overflow and underflow.
                if any(y != float(y) for y in (x, 7 * x / 4, 56 * x)):
                    excluded.add(name)
    return excluded


def vary(source, target, seed, *, duplicate, split=False, odd=False):
    """Change row units and signs, optionally adding copies or splitting equalities."""
    rng = Random(seed)
    images = {}
    factors = (-8, -4, -2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2, 4, 8)
    lines = []
    section = ""
    used = set()
    text = source.read_text().splitlines()
    excluded = dyadic_only(text) if odd else set()

    def multiplier(name):
        factor = rng.choice(factors)
        if odd and name not in excluded:
            factor *= rng.choice((3, 5, 7))
        return factor

    for line in text:
        words = line.split()
        if not words or line.startswith("*"):
            lines.append(line)
            continue
        if not line[0].isspace():
            section = words[0].upper()
            if section not in ("NAME", "ROWS", "COLUMNS", "RHS", "BOUNDS", "ENDATA"):
                raise ValueError(f"unsupported MPS section {section}")
        elif section == "ROWS":
            kind, name = words
            if name in used:
                raise ValueError(f"row name collision for {name}")
            used.add(name)
            if kind != "N":
                side = "L" if split and kind == "E" else kind
                outputs = [(name, multiplier(name), side)]
                if split and kind == "E":
                    outputs.append((f"lower_{name}", multiplier(name), "G"))
                if duplicate and rng.randrange(3) == 0:
                    outputs.append((f"copy_{name}", multiplier(name), side))
                for dest, _, _ in outputs[1:]:
                    if dest in used:
                        raise ValueError(f"row name collision for {dest}")
                    used.add(dest)
                images[name] = outputs
                for dest, factor, which in outputs:
                    side = (
                        which if factor > 0 else {"G": "L", "L": "G", "E": "E"}[which]
                    )
                    lines.append(f" {side} {dest}")
                continue
        elif section in ("COLUMNS", "RHS") and words[1].upper() != "'MARKER'":
            for name, value in zip(words[1::2], words[2::2], strict=True):
                for dest, factor, _ in images.get(name, [(name, 1, "N")]):
                    lines.append(f"    {words[0]} {dest} {scaled(value, factor)}")
            continue
        lines.append(line)
    target.write_text("\n".join(lines) + "\n")
    reorder_rows(target, target, seed)
    reorder_columns(target, target, seed + 1)


def add_slacks(source, target, seed, *, partial=False):
    """Express finite one-sided rows as equalities with nonnegative variables."""
    rng = Random(seed + 2)
    rows = []
    slacks = []
    added = set()
    section = ""
    for line in source.read_text().splitlines():
        words = line.split()
        if words and not line.startswith("*"):
            if not line[0].isspace():
                section = words[0].upper()
                if section == "COLUMNS":
                    rows.append(line)
                    rows.extend(slacks)
                    continue
                if section == "RANGES":
                    raise ValueError("unsupported ranges")
            elif section == "ROWS" and words[0] in ("L", "G"):
                if partial and rng.randrange(2):
                    rows.append(line)
                    continue
                kind, name = words
                scale = rng.choice((0.5, 1, 2, 3, 7)) * (1 if kind == "L" else -1)
                new = f"aux_{len(slacks)}"
                added.add(new)
                slacks.append(f"    {new} {name} {scale}")
                line = f" E {name}"
            elif section == "COLUMNS" and words[0] in added:
                raise ValueError(f"slack name collision for {words[0]}")
        rows.append(line)
    target.write_text("\n".join(rows) + "\n")
    reorder_rows(target, target, seed)
    reorder_columns(target, target, seed + 1)


def add_objective(source, target, seed):
    """Move the linear objective into a signed, free continuous variable."""
    rng = Random(seed + 3)
    sign = rng.choice((-1, 1))
    scale = rng.choice((-4, -1, -0.5, 0.25, 1, 2))
    objective = None
    section = ""
    bounds = None
    lines = []
    for line in source.read_text().splitlines():
        words = line.split()
        if not words or line.startswith("*"):
            lines.append(line)
            continue
        if not line[0].isspace():
            section = words[0].upper()
            if section == "COLUMNS":
                if objective is None:
                    raise ValueError("missing objective")
                lines.extend(
                    [
                        " E aux_price",
                        line,
                        f"    aux_value {objective} {sign} aux_price {-scale * sign}",
                    ]
                )
                continue
            if section == "BOUNDS":
                bounds = "bnd"
            if section == "ENDATA":
                if bounds is None:
                    lines.append("BOUNDS")
                lines.append(f" FR {bounds or 'bnd'} aux_value")
        elif section == "ROWS":
            kind, name = words
            if name == "aux_price":
                raise ValueError("objective row collision")
            # Only the first N row carries prices.
            if kind == "N" and objective is None:
                objective = name
        elif section == "COLUMNS" and words[1].upper() != "'MARKER'":
            if words[0] == "aux_value":
                raise ValueError("objective column collision")
            for name, value in zip(words[1::2], words[2::2], strict=True):
                if name == objective:
                    name, value = "aux_price", scaled(value, scale)
                lines.append(f"    {words[0]} {name} {value}")
            continue
        elif section == "BOUNDS":
            bounds = words[1]
        lines.append(line)
    target.write_text("\n".join(lines) + "\n")
    reorder_rows(target, target, seed + 2)
    reorder_columns(target, target, seed + 3)


class Coordinate(NamedTuple):
    """The transformed decision equals sign * x + origin."""

    sign: int
    origin: int
    binary: bool = True

    @property
    def lower(self):
        """Change to the lower bound. Only unit intervals can reverse."""
        return self.origin + min(self.sign, 0)


def reindex(
    source, target, seed, domains, *, shift=False, reverse=True, general=False, positive=False
):
    """Translate finite lower bounds and optionally reverse binary domains."""
    import highspy

    rng = Random(seed)
    offsets = (11, 13, 19, 2, 4, 9) if positive else (-7, -3, -2, 2, 4, 9)
    plan = {}
    for name, (kind, lo, hi, _) in domains.items():
        if kind != highspy.HighsVarType.kInteger or (lo, hi) != (0, 1):
            if (
                general
                and kind in (
                    highspy.HighsVarType.kInteger,
                    highspy.HighsVarType.kContinuous,
                )
                and lo < hi
                and abs(lo) < 2**40
                and lo.is_integer()
                and (hi == math.inf or (abs(hi) < 2**40 and hi.is_integer()))
                and rng.randrange(2)
            ):
                origin = rng.choice(offsets)
                plan[name] = Coordinate(1, origin, binary=False)
            continue
        sign = -1 if reverse and rng.randrange(2) else 1
        lower = rng.choice((-7, -3, -2, 2, 4, 9)) if shift and rng.randrange(2) else 0
        if sign < 0 or lower:
            plan[name] = Coordinate(sign, lower - min(sign, 0))
    candidates = {name: [] for name in plan}
    source_lines = source.read_text().splitlines()
    section = ""
    rhs = {}
    label = None
    lines = []
    position = None
    for line in source_lines:
        words = line.split()
        if words and not line.startswith("*"):
            if not line[0].isspace():
                section = words[0].upper()
                if section == "RANGES":
                    raise ValueError("unsupported ranges")
                if section == "RHS":
                    position = len(lines) + 1
            elif section == "RHS":
                if label is not None and label != words[0]:
                    raise ValueError("multiple RHS vectors")
                label = words[0]
                for name, value in zip(words[1::2], words[2::2], strict=True):
                    if name in rhs:
                        raise ValueError(f"duplicate RHS for {name}")
                    rhs[name] = Decimal(value.upper().replace("D", "E"))
                continue
            elif (
                section == "COLUMNS"
                and words[0] in candidates
                and words[1].upper() != "'MARKER'"
            ):
                for name, value in zip(words[1::2], words[2::2], strict=True):
                    candidates[words[0]].append(
                        (name, Decimal(value.upper().replace("D", "E")))
                    )
        lines.append(line)
    if position is None:
        raise ValueError("missing RHS section")

    # Each changed side (including the negated objective offset) must
    # remain exact in decimal and after parsing into binary64.
    changes = {}
    with localcontext() as ctx:
        ctx.prec = 800
        for column, terms in candidates.items():
            move = plan[column]
            multiple = move.sign * move.origin
            updates = {}
            for name, value in terms:
                old = updates.get(name, rhs.get(name, Decimal(0)))
                new = old + multiple * value
                if (
                    not math.isfinite(float(new))
                    or Fraction(new) != Fraction(old) + multiple * Fraction(value)
                    or Fraction(float(new))
                    != Fraction(float(old)) + multiple * Fraction(float(value))
                ):
                    break
                updates[name] = new
            else:
                rhs.update(updates)
                changes[column] = move

    lines[position:position] = [
        f"    {label or 'rhs'} {name} {value}" for name, value in rhs.items()
    ]
    output = []
    section = ""
    bounds = None
    moved = {name: move.lower for name, move in changes.items() if move.lower}
    for line in lines:
        words = line.split()
        if words and not line.startswith("*"):
            if not line[0].isspace():
                section = words[0].upper()
                if section == "BOUNDS":
                    bounds = "bnd"
                if section == "ENDATA" and moved:
                    if bounds is None:
                        output.append("BOUNDS")
                    label = bounds or "bnd"
                    for name, delta in moved.items():
                        kind, lo, hi, _ = domains[name]
                        integer = kind == highspy.HighsVarType.kInteger
                        low, high = ("LI", "UI") if integer else ("LO", "UP")
                        output.append(f" {low} {label} {name} {int(lo) + delta}")
                        if math.isfinite(hi):
                            output.append(f" {high} {label} {name} {int(hi) + delta}")
                        else:
                            output.append(f" PL {label} {name}")
            elif section == "BOUNDS":
                bounds = words[1]
                if words[2] in moved:
                    continue
            elif (
                section == "COLUMNS"
                and words[0] in changes
                and changes[words[0]].sign < 0
                and words[1].upper() != "'MARKER'"
            ):
                for name, value in zip(words[1::2], words[2::2], strict=True):
                    output.append(f"    {words[0]} {name} {scaled(value, -1)}")
                continue
        output.append(line)
    target.write_text("\n".join(output) + "\n")
    return changes


def add_copies(source, target, seed, original, *, units=False):
    """Move terms from x to a free z with x = factor * z."""
    # Odd factors are safe on integer data that still fit in 53 bits.
    # Otherwise use only powers of two to keep every parsed coefficient.
    dyadic = set()
    lines = source.read_text().splitlines()
    section = ""
    pool = {}
    bound = "bnd"
    has_bounds = False
    for line in lines:
        words = line.split()
        if not words or line.startswith("*"):
            continue
        if not line[0].isspace():
            section = words[0].upper()
            has_bounds |= section == "BOUNDS"
        elif (
            section == "COLUMNS"
            and words[0] in original
            and words[1].upper() != "'MARKER'"
        ):
            pool[words[0]] = pool.get(words[0], 0) + len(words[1::2])
            if units:
                for word in words[2::2]:
                    value = Fraction(word.lower().replace("d", "e"))
                    if value.denominator != 1 or abs(value) >= 1 << 46:
                        dyadic.add(words[0])
        elif section == "BOUNDS":
            bound = words[1]

    rng = Random(seed + 47)
    eligible = [name for name, count in pool.items() if count >= 2]
    rng.shuffle(eligible)
    moved = {}
    definitions = {}
    copies = {}
    rows = []
    columns = {}
    bounds = []
    for i, name in enumerate(eligible[: (len(eligible) + 2) // 3]):
        key, row = f"copy_{i}", f"join_{i}"
        if key in original:
            raise ValueError(f"duplicate column {key}")
        sign = rng.choice((-1, 1))
        weight = rng.choice((-7, -3, -1, 0.5, 1, 4))
        unit = 1
        if units:
            factors = (0.25, 0.5, 2, 4, 8)
            if name not in dyadic:
                factors += (3, 5, 6, 7, 10, 12, 25, 60, 100)
            unit = rng.choice(factors)
        copies[key] = (name, Fraction(sign) / Fraction(unit) if units else sign)
        count = pool[name]
        chosen = [False] * count
        for k in rng.sample(range(count), rng.randrange(1, count)):
            chosen[k] = True
        moved[name] = (key, sign * unit, iter(chosen))
        definitions[name] = f"    {name} {row} {-sign * weight}"
        rows.append(f" E {row}")
        columns[key] = [f"    {key} {row} {weight * unit}"]
        bounds.append(f" FR {bound} {key}")

    collisions = {row.split()[1] for row in rows}
    section = ""
    body = []
    for line in lines:
        words = line.split()
        if words and not line.startswith("*"):
            if not line[0].isspace():
                section = words[0].upper()
                if section == "COLUMNS":
                    body.extend(rows)
                    insertion = len(body) + 1
                elif section == "ENDATA" and bounds:
                    if not has_bounds:
                        body.append("BOUNDS")
                    body.extend(bounds)
            elif section == "ROWS" and words[1] in collisions:
                raise ValueError(f"duplicate row {words[1]}")
            elif section == "COLUMNS" and words[1].upper() != "'MARKER'":
                name = words[0]
                if name in copies:
                    raise ValueError(f"duplicate column {name}")
                if name in moved:
                    if name in definitions:
                        body.append(definitions.pop(name))
                    key, factor, choices = moved[name]
                    for r, value in zip(words[1::2], words[2::2], strict=True):
                        if next(choices):
                            columns[key].append(f"    {key} {r} {scaled(value, factor)}")
                        else:
                            body.append(f"    {name} {r} {value}")
                    continue
        body.append(line)
    body[insertion:insertion] = itertools.chain.from_iterable(columns.values())
    target.write_text("\n".join(body) + "\n")
    reorder_rows(target, target, seed + 7)
    reorder_columns(target, target, seed + 9)
    return copies


def original_terms(terms, lo, hi, copies, links):
    """Check defining rows separately from all other uses of the copy."""
    if len(terms) == 2 and lo == hi == 0:
        for i in (0, 1):
            name, a = terms[i]
            other, b = terms[1 - i]
            if (
                name in copies
                and copies[name][0] == other
                and a
                and b == -copies[name][1] * Fraction(a)
            ):
                links.add(name)
                return None
    restored = []
    for key, value in terms:
        if key in copies:
            key, factor = copies[key]
            value = factor * Fraction(value)
        restored.append((key, value))
    return sorted(restored)


def signature(path, *, project=None, changes=None, copies=None):
    """Independently compare domains, objective and exact rational inequalities."""
    import highspy

    solver = highspy.Highs()
    solver.silent()
    # Read, never optimize. A row multiplier can move a small term
    # below the default threshold for storing matrix coefficients.
    solver.setOptionValue("small_matrix_value", 1e-12)
    solver.setOptionValue("large_matrix_value", highspy.kHighsInf)
    if solver.readModel(str(path)) != highspy.HighsStatus.kOk:
        raise ValueError(f"could not read {path.name} without warnings")
    solver.ensureRowwise()
    p = solver.getLp()
    a = p.a_matrix_
    names = p.col_names_
    kinds = p.integrality_ or [highspy.HighsVarType.kContinuous] * p.num_col_
    columns = dict(
        zip(
            names,
            zip(kinds, p.col_lower_, p.col_upper_, p.col_cost_, strict=True),
            strict=True,
        )
    )
    if len(columns) != p.num_col_:
        raise ValueError("ambiguous MPS columns")
    links = set()
    for name, (base, factor) in (copies or {}).items():
        if (
            name not in columns
            or base not in columns
            or base in copies
            or not isinstance(factor, (int, Fraction))
            or not factor
        ):
            raise ValueError(f"invalid copy {name}")
        kind, lo, hi, cost = columns.pop(name)
        if kind != highspy.HighsVarType.kContinuous or (lo, hi) != (
            -math.inf,
            math.inf,
        ):
            raise ValueError(f"invalid copy domain {name}")
        kind, lo, hi, price = columns[base]
        columns[base] = kind, lo, hi, Fraction(price) + factor * Fraction(cost)
    extra = set(columns).difference(project) if project is not None else set()
    seen = set()
    prices = {}
    for name in extra:
        kind, lo, hi, price = columns.pop(name)
        if kind != highspy.HighsVarType.kContinuous:
            raise ValueError(f"invalid auxiliary domain {name}")
        if (lo, hi) == (-math.inf, math.inf) and price:
            prices[name] = Fraction(price)
        elif (lo, hi, price) != (0, math.inf, 0):
            raise ValueError(f"invalid slack column {name}")
    indices, values, ptr = a.index_, a.value_, a.start_
    lower, upper = p.row_lower_, p.row_upper_
    rows = set()
    for i, (start, end) in enumerate(itertools.pairwise(ptr)):
        terms = sorted((names[indices[k]], float(values[k])) for k in range(start, end))
        lo, hi = float(lower[i]), float(upper[i])
        if copies:
            terms = original_terms(terms, lo, hi, copies, links)
            if terms is None:
                continue
        if extra:
            auxiliary = [(n, v) for n, v in terms if n in extra]
            if auxiliary:
                if len(auxiliary) != 1 or lo != hi or not math.isfinite(lo):
                    raise ValueError("expected one auxiliary column per equality")
                name, value = auxiliary[0]
                if name in seen or value == 0:
                    raise ValueError(f"invalid auxiliary incidence {name}")
                seen.add(name)
                terms.remove(auxiliary[0])
                if name in prices:
                    if lo != 0:
                        raise ValueError("unexpected constant in objective equality")
                    ratio = prices[name] / Fraction(value)
                    for key, coefficient in terms:
                        kind, lb, ub, price = columns[key]
                        cost = Fraction(price) - ratio * Fraction(coefficient)
                        columns[key] = kind, lb, ub, cost
                    continue
                if value > 0:
                    lo = -math.inf
                else:
                    hi = math.inf
        if changes:
            # Convert the parsed constraint back using exact rationals,
            # independently of the generator's decimal arithmetic.
            shift = sum(
                (
                    Fraction(x) * changes[name].origin
                    for name, x in terms
                    if name in changes
                ),
                Fraction(),
            )
            terms = [
                (name, changes[name].sign * x if name in changes else x)
                for name, x in terms
            ]
            if math.isfinite(lo):
                lo = Fraction(lo) - shift
            if math.isfinite(hi):
                hi = Fraction(hi) - shift
        divisor = Fraction(terms[0][1] if terms else 1)
        if divisor < 0:
            lo, hi = hi, lo
        sides = tuple(
            Fraction(side) / divisor if math.isfinite(side) else side * float(divisor)
            for side in (lo, hi)
        )
        key = tuple((name, Fraction(x) / divisor) for name, x in terms)
        # Match every finite side individually. An equality represents
        # both directions, including when its value is exactly zero.
        for bound, value in zip(("lower", "upper"), sides, strict=True):
            if isinstance(value, Fraction):
                if key:
                    rows.add((key, bound, value))
                else:
                    # No leading coefficient fixes the sign or scale.
                    # Express each constant side as 0 <= -1, 0 or 1.
                    slack = value if bound == "upper" else -value
                    rows.add((key, "upper", (slack > 0) - (slack < 0)))
    if copies and links != set(copies):
        raise ValueError("missing copy definition")
    if seen != extra:
        raise ValueError("unused auxiliary column")
    offset = Fraction(p.offset_)
    for name, move in (changes or {}).items():
        kind, lo, hi, price = columns[name]
        if not move.binary:
            offset += Fraction(price) * move.origin
            start = Fraction(lo) - move.origin
            end = Fraction(hi) - move.origin if math.isfinite(hi) else hi
            columns[name] = kind, start, end, price
            continue
        if kind != highspy.HighsVarType.kInteger or (lo, hi) != (
            move.lower,
            move.lower + 1,
        ):
            raise ValueError(f"invalid transformed domain {name}")
        offset += Fraction(price) * move.origin
        columns[name] = kind, 0, 1, move.sign * price
    return p.sense_, offset, columns, rows
