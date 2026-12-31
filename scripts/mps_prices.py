"""Move prices along equalities while retaining the exact objective.

The generator keeps decimal and binary64 arithmetic consistent. The
checker uses parsed, normalized rows and rational arithmetic to undo
every price change before comparing the two models.
"""

import math
from decimal import Decimal, Inexact, localcontext
from fractions import Fraction
from random import Random


def decimal(word):
    return Decimal(word.upper().replace("D", "E"))


def exact(old, value, multiplier):
    """Return a change only when it also holds exactly for the parsed doubles."""
    new = old + multiplier * value
    rounded = float(new)
    if not math.isfinite(rounded) or (new and not 1e-10 < abs(rounded) < 1e12):
        return None
    expected = Fraction(float(old)) + Fraction(multiplier) * Fraction(float(value))
    if Fraction(rounded) != expected:
        return None
    return new


def read(lines):
    equations = {}
    prices = {}
    rhs = {}
    objective = None
    section = ""
    for line in lines:
        words = line.split()
        if not words or line.startswith("*"):
            continue
        if not line[0].isspace():
            section = words[0].upper()
            if section == "RANGES":
                raise ValueError("unsupported ranges")
        elif section == "ROWS":
            kind, name = words
            if kind == "E":
                if name in equations:
                    raise ValueError("duplicate equation name")
                equations[name] = {}
            if kind == "N" and objective is None:
                objective = name
        elif section == "RHS":
            for name, value in zip(words[1::2], words[2::2], strict=True):
                if name in rhs:
                    raise ValueError("duplicate RHS")
                rhs[name] = decimal(value)
        elif section == "COLUMNS" and words[1].upper() != "'MARKER'":
            col = words[0]
            for name, value in zip(words[1::2], words[2::2], strict=True):
                if name == objective:
                    if col in prices:
                        raise ValueError("duplicate price")
                    prices[col] = decimal(value)
                elif name in equations and decimal(value):
                    if col in equations[name]:
                        raise ValueError("duplicate row coefficient")
                    equations[name][col] = decimal(value)
    if objective is None:
        raise ValueError("missing objective")
    return objective, prices, rhs, equations


def transfer_prices(source, target, seed):
    lines = source.read_text().splitlines()
    objective, prices, rhs, equations = read(lines)
    # Adding w (a.x - b) changes c by w a and the offset by -w b.
    # MPS stores the negative of that offset on the objective row.
    constant = rhs.get(objective, Decimal())
    rows = list(equations)
    rng = Random(seed + 47)
    rng.shuffle(rows)
    witness = []
    with localcontext() as context:
        # Enough places to add finite binary64 inputs at both ends of
        # their exponent range. Reject any inexact decimal arithmetic.
        context.prec = 800
        context.traps[Inexact] = True
        for row in rows:
            terms = equations[row]
            if not terms or rng.randrange(3) == 0:
                continue
            multiplier = Decimal(rng.choice((-4, -2, -1, 0.5, 1, 2)))
            value = rhs.get(row, Decimal())
            updated = exact(constant, value, multiplier)
            if updated is None:
                continue
            amendments = {}
            for name, a in terms.items():
                price = exact(prices.get(name, Decimal()), a, multiplier)
                if price is None:
                    break
                amendments[name] = price
            else:
                prices.update(amendments)
                constant = updated
                witness.append((terms, value, multiplier))
    if witness:
        render(target, lines, objective, prices, constant)
    elif source != target:
        target.write_bytes(source.read_bytes())
    return witness


def render(target, lines, objective, prices, constant):
    output = []
    section = ""
    label = None
    position = None
    for line in lines:
        words = line.split()
        if words and not line.startswith("*"):
            if not line[0].isspace():
                section = words[0].upper()
                if section == "RHS":
                    position = len(output) + 1
            elif section == "COLUMNS" and words[1].upper() != "'MARKER'":
                col = words[0]
                if col in prices:
                    output.append(f"    {col} {objective} {prices.pop(col)}")
                for name, value in zip(words[1::2], words[2::2], strict=True):
                    if name != objective:
                        output.append(f"    {col} {name} {value}")
                continue
            elif section == "RHS":
                if label is not None and label != words[0]:
                    raise ValueError("multiple RHS vectors")
                label = words[0]
                for name, value in zip(words[1::2], words[2::2], strict=True):
                    if name != objective:
                        output.append(f"    {label} {name} {value}")
                continue
        output.append(line)
    if prices or position is None:
        raise ValueError("missing input column or RHS")
    if constant:
        output.insert(position, f"    {label or 'rhs'} {objective} {constant}")
    target.write_text("\n".join(output) + "\n")


def restore_prices(parsed, witness):
    sense, offset, columns, rows = parsed
    columns = columns.copy()
    for terms, rhs, multiplier in witness:
        first = Fraction(float(terms[min(terms)]))
        key = tuple(sorted((n, Fraction(float(v)) / first) for n, v in terms.items()))
        target = Fraction(float(rhs)) / first
        if any((key, side, target) not in rows for side in ("lower", "upper")):
            raise ValueError("price change needs an equality")
        weight = Fraction(multiplier) * first
        offset += weight * target
        for name, value in key:
            kind, lo, hi, price = columns[name]
            columns[name] = kind, lo, hi, Fraction(price) - weight * value
    return sense, offset, columns, rows
