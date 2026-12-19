"""Generated checks for the midpoint search and independent Farey verifier."""

import unittest
from fractions import Fraction
from math import ceil, floor

from slab_certificate import bracket, simplest, support


class SlabTest(unittest.TestCase):
    def test_intervals(self):
        points = sorted({Fraction(i, j) for j in range(1, 10) for i in range(-10, 11)})
        for index, lo in enumerate(points):
            for hi in points[index:]:
                d = next(k for k in range(1, 10) if ceil(lo * k) <= floor(hi * k))
                self.assertEqual(simplest(lo, hi), d, (lo, hi))
                for k in range(1, 11):
                    m = ceil(lo * k)
                    self.assertEqual(bracket(lo, hi, m, k), d == k, (lo, hi, m, k))
                    self.assertFalse(bracket(lo, hi, m - 1, k), (lo, hi, m, k))

    def test_residual(self):
        rows = [({0: 1, 1: 2}, 3, 7)]
        boxes = [(None, None), (1, 2)]
        for sign, want in [(1, -1), (-1, 5)]:
            self.assertEqual(support(rows, boxes, 0, sign, [[0, sign, 1]]), want)
            self.assertIsNone(support(rows, boxes, 0, sign, []))


if __name__ == "__main__":
    unittest.main()
