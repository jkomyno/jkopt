"""Small exact controls for the shared-factor benchmark audit."""

import unittest
from fractions import Fraction as Q

from check_shared_products import LIMIT, K, Model, N, fixed, verified


def example():
    # Nineteen fixed losses of four, then max(u, 2-u).
    rows = [{} for _ in range(402)]
    rhs = [Q(0)] * 402
    for i in range(N):
        for j in (2 + i, 2 + i + N):
            rows[j] = {2: Q(1), j + 1: Q(1)}
        if i < 19:
            rhs[2 + i] = Q(4)
        for axis in (0, 1):
            t = 102 + i + axis * 3 * N
            z, bit = i + 103 + axis * N, i + 203
            rows[t] = {axis: 1, z: -1, bit: LIMIT}
            rhs[t] = LIMIT
            rows[t + N] = {axis: -1, z: 1}
            rows[t + 2 * N] = {z: 1, bit: -LIMIT}
    rows[21][0] = Q(-1)
    rows[22][0] = Q(1)
    rhs[22] = Q(2)
    costs = [Q(0), Q(1), Q(K)] + [Q(1)] * 100 + [Q(0)] * 100 + [Q(1)] * 50
    return Model(costs, rows, rhs)


class SharedProducts(unittest.TestCase):
    def test_exact_intersection_and_prices(self):
        p = example()
        p.validate()
        x, weights = fixed(p, p.products([0] * N, Q(9, 10), Q(0)))
        self.assertEqual(p.audit(x)[:3], (77, 0, 0))
        self.assertEqual(x[:3], [1, 0, 1])
        self.assertEqual(weights[19:21], [Q(1, 2), Q(1, 2)])
        x[2] -= Q(1, 10**40)
        self.assertGreater(p.audit(x)[2], 0)

    def test_fixed_price_requires_a_valid_slope(self):
        p = example()
        p.costs[1] = -1
        with self.assertRaisesRegex(ValueError, "unsupported fixed optimum"):
            fixed(p, p.products([0] * N, Q(1), Q(0)))

    def test_fractional_bit_and_wrong_product(self):
        p = example()
        x = p.products([1] * N, Q(1), Q(0))
        x[203] -= Q(1, 100_000)
        self.assertEqual(p.audit(x)[1], Q(1, 100_000))
        x[203] = 0
        self.assertEqual(p.audit(x)[2], 1)
        with self.assertRaisesRegex(ValueError, "nonbinary assignment"):
            p.products([Q(1, 2)] * N, Q(0), Q(0))

    def test_bad_envelope_or_input(self):
        p = example()
        p.rhs[102] += 1
        with self.assertRaisesRegex(ValueError, "missing product row"):
            p.validate()
        with self.assertRaisesRegex(ValueError, "input hash mismatch"):
            verified(b"file", "not the same")


if __name__ == "__main__":
    unittest.main()
