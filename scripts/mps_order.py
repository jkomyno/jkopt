"""Permute named MPS records without rewriting their decimal coefficients."""

import random
from itertools import chain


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
