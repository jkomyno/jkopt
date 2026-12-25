"""Read Conic Benchmark Format (CBF) files with linear, quadratic and rotated cones.

The model is `min or max c'x + c0` subject to `A x + b` in the constraint cones and `x` in
the variable cones. Cone codes follow the CBF manual: `F` free, `L+` nonnegative, `L-`
nonpositive, `L=` zero, `Q` with `x1 >= ||x[1:]||` and `QR` with
`2 x1 x2 >= ||x[2:]||^2`, `x1, x2 >= 0`.
"""

from typing import NamedTuple

LINEAR = ("F", "L+", "L-", "L=")
SUPPORTED = (*LINEAR, "Q", "QR")
# Sections whose presence alone puts a file outside the continuous second-order cone model.
UNSUPPORTED = ("PSDVAR", "PSDCON", "OBJFCOORD", "FCOORD", "HCOORD", "DCOORD", "POWCONES",
               "POW*CONES", "CHANGE")


class Unsupported(ValueError):
    """The file is valid CBF that this model cannot express."""


class Cbf(NamedTuple):
    sense: str  # MIN or MAX
    n: int
    m: int
    var_cones: list[tuple[str, int]]
    con_cones: list[tuple[str, int]]
    c: list[tuple[int, float]]
    c0: float
    a: list[tuple[int, int, float]]
    b: list[tuple[int, float]]


def read(text, *, number=float):
    """Parse linear and second-order cones. Use number=Fraction to retain decimal data.

    Raise Unsupported for integer, PSD, power or exponential models.
    """
    return _read(text, number, mixed=False)[0]


def read_mixed(text, *, number=float):
    """Return a CBF model and its zero-based integer columns, including an empty list for SOCP."""
    return _read(text, number, mixed=True)


def _read(text, number, *, mixed):
    lines = (line.strip() for line in text.splitlines())
    lines = (line for line in lines if line and not line.startswith("#"))
    sense, n, m, c0 = None, None, 0, 0.0
    var_cones, con_cones, c, a, b = [], [], [], [], []
    integers = []

    def cones():
        total, count = map(int, next(lines).split())
        blocks = []
        for _ in range(count):
            kind, size = next(lines).split()
            if kind not in SUPPORTED:
                raise Unsupported(f"{kind} cone")
            blocks.append((kind, int(size)))
        if sum(size for _, size in blocks) != total:
            raise ValueError("cone sizes do not add up")
        return total, blocks

    def entries(width):
        for _ in range(int(next(lines))):
            *index, value = next(lines).split()
            if len(index) != width:
                raise ValueError("wrong coordinate arity")
            yield *map(int, index), number(value)

    for keyword in lines:
        if keyword in UNSUPPORTED:
            raise Unsupported(keyword)
        if keyword == "VER":
            if int(next(lines)) not in (1, 2, 3, 4):
                raise Unsupported("CBF version")
        elif keyword == "OBJSENSE":
            sense = next(lines).upper()
            if sense not in ("MIN", "MAX"):
                raise ValueError(f"objective sense {sense}")
        elif keyword == "VAR":
            n, var_cones = cones()
        elif keyword == "CON":
            m, con_cones = cones()
        elif keyword == "INT":
            count = int(next(lines))
            if count < 0:
                raise ValueError("negative INT count")
            if count and not mixed:
                raise Unsupported("INT")
            for _ in range(count):
                integers.append(int(next(lines)))
        elif keyword == "OBJACOORD":
            c = list(entries(1))
        elif keyword == "OBJBCOORD":
            c0 = number(next(lines))
        elif keyword == "ACOORD":
            a = list(entries(2))
        elif keyword == "BCOORD":
            b = list(entries(1))
        else:
            raise ValueError(f"unknown keyword {keyword}")
    if sense is None or n is None:
        raise ValueError("missing OBJSENSE or VAR")
    if len(set(integers)) != len(integers) or any(not 0 <= j < n for j in integers):
        raise ValueError("duplicate or out-of-range INT column")
    if any(not 0 <= j < n for j, _ in c) or any(not (0 <= i < m and 0 <= j < n) for i, j, _ in a) \
            or any(not 0 <= i < m for i, _ in b):
        raise ValueError("coordinate out of range")
    for kind, size in var_cones + con_cones:
        if kind == "Q" and size < 1 or kind == "QR" and size < 2:
            raise ValueError(f"{kind} cone of size {size}")
    return Cbf(sense, n, m, var_cones, con_cones, c, c0, a, b), integers
