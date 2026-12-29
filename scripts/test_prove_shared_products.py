"""Cross-check exact binary bounds and corrupted proof handling."""

import random
import unittest
from fractions import Fraction as Q
from itertools import product

from check_shared_products import fixed
from prove_shared_products import (
    certify,
    corners,
    partition,
    propose,
    read_hint,
    replay,
)
from test_check_shared_products import example


class Proof(unittest.TestCase):
    def test_hint_reconstructs_prices_and_rejects_missing_or_fractional_switches(self):
        p = example()
        rows = [f"C{j + 1:04}\t{int(j == 0)}" for j in range(253)]
        x, weights = fixed(p, read_hint(reversed(rows)))
        proof = list(partition(p, x, weights, "decimal"))
        self.assertEqual(replay(p, x, weights, "decimal", proof), 77)
        for bad in (rows[:-1], rows + rows[:1], rows[:-1] + ["C0253\t0.99999"]):
            with self.assertRaises(ValueError):
                read_hint(bad)

    def test_integer_price_search_against_all_masks(self):
        rng = random.Random(38915)
        for n in range(1, 9):
            bits = list(product((0, 1), repeat=n))
            for _ in range(16):
                a, b, c = [
                    [rng.randrange(-7, 8) for _ in range(n + 1)] for _ in range(3)
                ]

                def dot(row, x):
                    return sum(i * j for i, j in zip(row[1:], x, strict=True))

                feasible = [x for x in bits if dot(a, x) <= a[0] and dot(b, x) <= b[0]]
                for offset in (-1, 0, 1):
                    if feasible:
                        c[0] = offset - min(dot(c, x) for x in feasible)
                    valid = all(c[0] + dot(c, x) >= 0 for x in feasible)
                    for price in ((0, 0, 1), (12, 29, 3), propose(c, a, b)):
                        self.assertEqual(certify(c, a, b, price) is not None, valid)

    def test_price_signs_and_denominator(self):
        for price in ((0, -1, 1), (-1, 0, 1), (0, 0, 0)):
            with self.assertRaisesRegex(ValueError, "invalid price"):
                certify([0], [0], [0], price)

    def test_trapezoid_does_not_cross_zero(self):
        with self.assertRaisesRegex(ValueError, "invalid interval"):
            list(corners(-1, 1))

    def test_partition_must_be_complete(self):
        p = example()
        x, weights = fixed(p, p.products([0] * 50, Q(1), Q(0)))
        rows = list(partition(p, x, weights, "decimal"))
        self.assertEqual(replay(p, x, weights, "decimal", rows), 77)
        for missing in (rows[4:], rows[:-4], rows[1:], list(reversed(rows))):
            with self.assertRaises(ValueError):
                replay(p, x, weights, "decimal", missing)
        rows[0] = (*rows[0][:-1], -1)
        with self.assertRaisesRegex(ValueError, "unproved corner"):
            replay(p, x, weights, "decimal", rows)


if __name__ == "__main__":
    unittest.main()
