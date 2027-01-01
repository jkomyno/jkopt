# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Negative controls for the binary64 spacing diagnostic."""

import unittest
from fractions import Fraction
from itertools import product

from prove_slack_spacing import conflict, enclose, exclude, tighten

LARGE = 1 << 27


class SlackSpacing(unittest.TestCase):
    @staticmethod
    def restriction(*, shift=1, scale=3, base=3 * LARGE + 5, direction=1, first=3):
        a = {"x": 1, "b": base + 10, "p": first}
        b = {"x": direction, "c": base + 7, "q": scale}
        rows = [(a, base, base), (b, base + shift, base + shift)]
        return conflict(rows, {"p": 0, "q": 0}, {"x": 0}, {"b", "c"}, [-2], [4])

    def test_conflict_requires_an_active_switch(self):
        # Both zero would put two large slacks on incompatible grids.
        # Either one active implies -x >= 10 or -x >= 6, less one unit.
        self.assertEqual(self.restriction(), [[([(0, -1)], 9)], [([(0, -1)], 5)]])

    def test_opposite_terms_cancel_by_addition(self):
        # Both zero would leave a gap of 3 * 2^-27. Reducing the sum
        # by one makes the gap small enough to fit two tolerances.
        args = {"first": 7, "scale": 7, "direction": -1, "base": 7 * (1 << 25) + 5}
        self.assertEqual(
            self.restriction(shift=0, **args),
            [[([(0, -1)], 9)], [([(0, 1)], 6)]],
        )
        with self.assertRaisesRegex(ValueError, "no incompatible"):
            self.restriction(shift=-1, **args)

    def test_compatible_or_unbounded_spacing_fails_closed(self):
        for changes in (
            {"shift": 3},
            {"scale": 2},
            {"scale": 0.5},
            {"base": 3 * LARGE + 4},
            {"direction": -1, "shift": 2},
            {"shift": 0.5},
        ):
            with (
                self.subTest(changes=changes),
                self.assertRaisesRegex(ValueError, "no incompatible"),
            ):
                self.restriction(**changes)

    def test_contraction_keeps_fractional_coordinates(self):
        # Exhaust the half-unit grid, including negative coefficients.
        grid = [Fraction(i, 2) for i in range(-4, 5)]
        for a, b in product((-3, -1, 1, 2), repeat=2):
            for rhs in (-3, 0, 3, 6, 9):
                lo, hi = [-2, -2], [2, 2]
                kept = tighten([(0, a), (1, b)], rhs, lo, hi)
                for x, y in product(grid, repeat=2):
                    if a * x + b * y >= rhs:
                        self.assertTrue(kept)
                        self.assertTrue(lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1])

    def test_union_is_not_an_intersection(self):
        left = [([(0, -1)], 1)]
        right = [([(0, 1)], 1)]
        lo, hi = [-2], [2]
        self.assertEqual(enclose([left, right], lo, hi), (lo, hi))
        with self.assertRaisesRegex(ValueError, "unexcluded"):
            exclude(lo, hi, [[left, right]])
        self.assertEqual(exclude(lo, hi, [[left], [right]]), 1)
        with self.assertRaises(ValueError):
            exclude(lo, hi, [[left], [right]], limit=0)


if __name__ == "__main__":
    unittest.main()
