"""Recompute primal and dual bounds on the twelve free convex regression QPs."""

from fractions import Fraction
from pathlib import Path
import sys
import tempfile

from jkopt import _native

from compare import digest
from parity import ROOT
from public_cases import cases

sys.path.insert(0, str(ROOT / "scripts"))
from bound_liswet import bounds


def convex_envelope(point):
    """Interpolate the lower hull exactly to avoid accumulating local roundoff."""
    x = [Fraction(float(v)) for v in point]
    hull = []
    for i, value in enumerate(x):
        while len(hull) >= 2:
            a, b = hull[-2:]
            if (x[b] - x[a]) * (i - b) <= (value - x[b]) * (b - a):
                break
            hull.pop()
        hull.append(i)
    for a, b in zip(hull, hull[1:]):
        slope = (x[b] - x[a]) / (b - a)
        for i in range(a + 1, b):
            x[i] = x[a] + (i - a) * slope
    return x


def main():
    checked = 0
    with tempfile.TemporaryDirectory() as tmp:
        point = Path(tmp) / "point.tsv"
        for path, _, _, sha in cases():
            if not path.stem.startswith("liswet"):
                continue
            if digest(path) != sha:
                raise ValueError(f"{path} changed")
            model = _native.parse_qps(path.read_text())
            result = _native.Solver(model.problem, method="auto", iteration_limit=100000).solve()
            if result.status != "optimal":
                raise ValueError(f"{path} returned {result.status}")
            with point.open("w") as stream:
                print("name\tvalue", file=stream)
                primal = convex_envelope(result.x)
                dual = [Fraction(float(v)) for v in result.y]
                for names, values in ((model.column_names, primal), (model.row_names, dual)):
                    for name, value in zip(names, values, strict=True):
                        print(name, value, sep="\t", file=stream)
            lo, hi = bounds(path, point)
            allowance = (1 + abs(lo)) / 100000
            value = Fraction(float(result.objective))
            if not (0 <= hi - lo <= allowance and lo - allowance <= value <= hi + allowance):
                raise ValueError(f"{path} failed the objective check")
            print(path.stem, lo * 10**6 // 1, -(-hi * 10**6 // 1), sep="\t", flush=True)
            checked += 1
    if checked != 12:
        raise ValueError(f"expected 12 curves, got {checked}")


if __name__ == "__main__":
    main()
