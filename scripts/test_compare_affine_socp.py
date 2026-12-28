# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Controls for the affine-copy objective and original-coordinate check."""

import unittest

import numpy as np
from compare_affine_socp import (
    ASSEMBLY,
    BOUNDED,
    CHAINS,
    DEFINITIONS,
    LINKS,
    SQUARES,
    Model,
    bounded,
    check,
    copies,
    definitions,
    equality_chains,
    fill_control,
    generate,
    linked_squares,
)
from scipy import sparse


class LinkedCopies(unittest.TestCase):
    def test_swapping_rotated_heads_preserves_the_projected_targets_and_prices(self):
        n = 7
        for seed in range(6):
            points = []
            for kind in SQUARES:
                model, x, y, optimum = linked_squares(n, seed, kind)
                self.assertEqual(model.a.shape, (7 * n, 5 * n))
                *errors, value = check(model, x, y)
                self.assertLess(max(errors), 1e-12)
                self.assertAlmostEqual(value, optimum)
                prices = y[3 * n:4 * n]
                self.assertTrue(np.all(prices[1::2] > 0.))
                np.testing.assert_array_equal(prices[::2], 0.)
                points.append((x[:2 * n], y[:4 * n]))
            for left, right in zip(*points, strict=True):
                np.testing.assert_array_equal(left, right)

    def test_chain_prices_pass_on_anchored_and_free_endpoints(self):
        for seed, kind in enumerate(CHAINS):
            with self.subTest(kind=kind):
                model, x, y, optimum = equality_chains(5, seed, kind, length=9)
                anchored = kind.startswith("anchored")
                self.assertEqual(model.a.shape, (55 if anchored else 50, 45))
                self.assertEqual(np.count_nonzero(model.c), 1 if "local" in kind else 5)
                *errors, value = check(model, x, y)
                self.assertLess(max(errors), 1e-12)
                self.assertAlmostEqual(value, optimum)
                self.assertEqual(optimum == 0., anchored)
                self.assertGreater(check(model, x, np.zeros_like(y))[2], 1e-3)
                shifted = x.copy()
                shifted[0] += 1.
                self.assertGreater(check(model, shifted, y)[0], 1e-3)

    def test_mixed_chain_reference_is_not_a_zero_cost_default(self):
        for seed, kind in enumerate(CHAINS):
            model, optimum = generate(4, seed, kind)
            self.assertEqual(model.a.shape[1], 160)
            self.assertEqual(optimum < 0., kind.startswith("free"))

    def test_fill_witness_prices_and_box_size(self):
        for width in (32, 48, 64, 80):
            with self.subTest(width=width):
                model, x, y, optimum = fill_control(5, width)
                self.assertEqual(model.a.shape, (5 * (width + 3), 5 * (width + 1)))
                *errors, value = check(model, x, y)
                self.assertLess(max(errors), 1e-12)
                self.assertAlmostEqual(value, optimum)
                x[0] = 0.
                self.assertGreater(check(model, x, y)[1], 1e-4)
                x[0] = np.hypot(x[1], x[width])
                y[0] += 1.
                self.assertGreater(check(model, x, y)[2], 1e-4)

    def test_bounded_prices_and_links(self):
        n = 16
        for seed, kind in enumerate(BOUNDED):
            with self.subTest(kind=kind):
                model, x, y = bounded(n, seed, kind)
                *errors, value = check(model, x, y)
                self.assertLess(max(errors), 1e-12)
                self.assertGreater(value, 0)
                x[2 * n] += 1.
                self.assertGreater(check(model, x, y)[0], 1e-4)
                x[2 * n] -= 1.
                y[-3 * n - 1] = 1.
                self.assertGreater(check(model, x, y)[2], 1e-4)

    def test_redundant_bound_leaves_the_witness_unchanged(self):
        plain, x, y = bounded(12, 3, "reversed-bounds", levels=2)
        doubled, z, prices = bounded(12, 3, "duplicate", levels=2)
        np.testing.assert_array_equal(x, z)
        self.assertEqual(check(plain, x, y)[-1], check(doubled, z, prices)[-1])
        self.assertLess(max(check(doubled, z, prices)[:-1]), 1e-12)

    def test_extra_rows_are_slack_with_the_same_cost(self):
        n = 16
        for seed, kind in enumerate(ASSEMBLY):
            with self.subTest(kind=kind):
                plain, x, _ = bounded(n, seed, kind.replace("assembly", "bounds"), levels=12)
                extra, z, y = bounded(n, seed, kind, levels=12)
                np.testing.assert_array_equal(x, z)
                self.assertEqual(extra.a.nnz - plain.a.nnz, 40 * n)
                self.assertEqual(extra.c @ z, plain.c @ x)
                rows = slice(-11*n, -3*n)
                self.assertLess(np.max(extra.a[rows] @ z + extra.b[rows]), -3.)
                self.assertLess(max(check(extra, z, y)[:-1]), 1e-12)
                y[-3*n - 1] = -1.
                self.assertGreater(check(extra, z, y)[2], 1e-4)

    def test_fixed_columns_preserve_cost_and_dual(self):
        _, optimum = generate(32, 51645, "banded")
        for kind in LINKS + DEFINITIONS:
            with self.subTest(kind=kind):
                _, cost = generate(32, 2, kind)
                self.assertAlmostEqual(cost, optimum, places=12)

    def test_definitions_check_intermediate_values_and_prices(self):
        x = np.arange(1., 9.)
        c = x[::-1].copy()
        model = Model(1., c, 0., sparse.eye(8, format="csr"), -x, [("F", 8)], [("L=", 8)])
        for permuted in (False, True):
            with self.subTest(permuted=permuted):
                lifted, point, prices = definitions(model, x, c, 13, permuted)
                np.testing.assert_array_equal(point[-8:], x)
                *errors, value = check(lifted, point, prices)
                self.assertEqual(max(errors), 0.)
                self.assertEqual(value, c @ x)
                point[16] += 1.
                self.assertGreater(check(lifted, point, prices)[0], 1e-4)
                point[16] -= 1.
                prices[0] += 1.
                self.assertGreater(check(lifted, point, prices)[2], 1e-4)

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
