# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Controls for the affine-copy objective and original-coordinate check."""

import unittest

import numpy as np
from scipy import sparse

from compare_affine_socp import LINKS, Model, check, copies, generate


class LinkedCopies(unittest.TestCase):
    def test_fixed_columns_preserve_cost_and_dual(self):
        _, optimum = generate(32, 51645, "banded")
        for kind in LINKS:
            with self.subTest(kind=kind):
                _, cost = generate(32, 2, kind)
                self.assertAlmostEqual(cost, optimum, places=12)

    def test_fixed_column_scale(self):
        for exponent in (0, 60):
            _, cost = generate(8, exponent, "fixed-scale")
            self.assertEqual(cost, 40.)

    def test_orders_preserve_witness_and_detect_bad_link(self):
        cost = np.array([3., -2.])
        source = np.array([2., 4.])
        model = Model(1., cost, 0., sparse.eye(2, format="csr"), -source,
                      [("F", 2)], [("L=", 2)])
        for reverse in (False, True):
            with self.subTest(reverse=reverse):
                lifted, x, y = copies(model, source, cost, 13, reverse, minimum=6)
                self.assertEqual(len(x), 10)
                *errors, value = check(lifted, x, y)
                self.assertEqual(max(errors), 0.)
                self.assertEqual(value, -2.)
                x[2] += 1.
                self.assertGreater(check(lifted, x, y)[0], .01)
                x[2] -= 1.
                y[0] += 1.
                self.assertGreater(check(lifted, x, y)[2], .01)


if __name__ == "__main__":
    unittest.main()
