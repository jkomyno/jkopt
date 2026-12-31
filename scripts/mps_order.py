"""Order generated models and permute MPS records without changing their coefficients."""

import random
from itertools import chain, groupby


def ordered_names(rows, columns, order):
    """Use one random stream, shuffling rows first across all generated cases."""
    equations, names = list(rows), list(columns)
    if order == "reverse":
        equations.reverse()
        names.reverse()
    elif order not in (None, "original"):
        rng = random.Random(int(order))
        rng.shuffle(equations)
        rng.shuffle(names)
    return equations, names


def binary_mps(name, rows, columns, bounds, order):
    """Render a model with optional bounds on each variable.

    None marks a bit, an integer pair gives a general integer interval
    and a single number sets a continuous upper bound.
    """
    equations, names = ordered_names(rows, columns, order)
    lines = [f"NAME {name}", "ROWS", " N obj"]
    lines.extend(f" {rows[r][0]} {r}" for r in equations)
    lines.append("COLUMNS")
    for j in names:
        lines.extend(f"    {j} {r} {v}" for r, v in columns[j].items())
    lines.append("RHS")
    lines.extend(f"    rhs {r} {rows[r][1]}" for r in equations)
    lines.append("BOUNDS")
    for j in names:
        if j not in bounds:
            continue
        limit = bounds[j]
        if isinstance(limit, tuple):
            lo, hi = limit
            lines.extend((f" LI bnd {j} {lo}", f" UI bnd {j} {hi}"))
        else:
            lines.append(f" BV bnd {j}" if limit is None else f" UP bnd {j} {limit}")
    return "\n".join([*lines, "ENDATA", ""])


def reorder_rows(source, target, order):
    """Permute only named constraints. Keep objective rows and comments in place."""
    lines = source.read_bytes().splitlines(keepends=True)
    positions = []
    inside = False
    for i, line in enumerate(lines):
        if line.startswith(b"*") or not line.strip():
            continue
        token = line.split(None, 1)[0].upper()
        if not line[:1].isspace():
            if inside:
                break
            inside = token == b"ROWS"
        elif inside and token in (b"E", b"G", b"L"):
            positions.append(i)
    if not positions:
        raise ValueError(f"no constraint rows in {source.name}")
    rows = [lines[i] for i in positions]
    if order == "reverse":
        rows.reverse()
    else:
        random.Random(int(order)).shuffle(rows)
    for i, row in zip(positions, rows, strict=True):
        lines[i] = row
    target.write_bytes(b"".join(lines))


def reorder_columns(source, target, order):
    """Move whole columns within each run delimited by integer markers."""
    lines = source.read_bytes().splitlines(keepends=True)
    rng = None if order == "reverse" else random.Random(int(order))
    positions = []
    columns = []
    seen = set()

    def flush():
        if rng is None:
            columns.reverse()
        else:
            rng.shuffle(columns)
        for i, record in zip(positions, chain.from_iterable(columns), strict=True):
            lines[i] = record
        columns.clear()
        positions.clear()

    inside = False
    last = None
    for i, line in enumerate(lines):
        if line.startswith(b"*") or not line.strip():
            continue
        words = line.split()
        if not line[:1].isspace():
            if inside:
                break
            inside = words[0].upper() == b"COLUMNS"
        elif inside:
            if len(words) not in (3, 5):
                raise ValueError(f"expected a named column record at line {i + 1}")
            name = words[0]
            if words[1].upper() == b"'MARKER'":
                flush()
                last = None
                continue
            if name != last:
                if name in seen:
                    raise ValueError(f"noncontiguous column at line {i + 1}")
                seen.add(name)
                columns.append([])
                last = name
            columns[-1].append(line)
            positions.append(i)
    if not seen:
        raise ValueError(f"no column records in {source.name}")
    flush()
    target.write_bytes(b"".join(lines))


def netlib_permutations(text, start_seed, count):
    """Shuffle the previous order at each seed, as in the original Netlib traces."""
    lines = text.splitlines()
    start, end = lines.index("COLUMNS"), lines.index("RHS")
    positions = [i for i in range(lines.index("ROWS") + 1, start) if lines[i].split()[0] != "N"]
    rows = [lines[i] for i in positions]
    columns = [
        list(group)
        for _, group in groupby(
            lines[start + 1 : end], key=lambda v: v.split()[0]
        )
    ]
    for seed in range(start_seed, start_seed + count):
        rng = random.Random(seed)
        rng.shuffle(rows)
        for i, row in zip(positions, rows, strict=True):
            lines[i] = row
        rng.shuffle(columns)
        entries = chain.from_iterable(columns)
        yield seed, "\n".join(
            [*lines[:start + 1], *entries, *lines[end:], ""]
        ).encode()
