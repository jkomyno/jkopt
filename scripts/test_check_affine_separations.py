import unittest
from fractions import Fraction
from itertools import product

from check_affine_separations import SUITES, Case, generate, mps, optimum


class AffineSeparations(unittest.TestCase):
    def test_fractional_minimum_on_the_crease(self):
        # T >= max(x, y) and 2x + 3y >= 7 force T >= 7/5.
        rule = ((2, 3, 7),)
        case = Case(4, 5, 0, 0, (1, 1, 10), ((rule, ((1, 0, 4),)),))
        self.assertEqual(optimum(case), Fraction(84, 5))
        model = mps(case)
        self.assertIn("z0_0 f0_0_0 -7", model)
        self.assertIn("rhs pick0 1", model)

    def test_signed_rows_and_a_singleton(self):
        # 2x - y = 1 and x + y = 2.
        a = ((2, -1, 1), (-2, 1, -1))
        b = ((1, 1, 2), (-1, -1, -2))
        case = Case(3, 4, 1, 2, (2, 3, 1), ((a, a), (b, b)))
        self.assertEqual(optimum(case), 8)
        self.assertIn("z0_0 f0_0_0 -5", mps(case))
        with self.assertRaisesRegex(ValueError, "feasible"):
            optimum(case._replace(width=0))

    def test_rule_permutations_and_fractional_vertices(self):
        for suite in SUITES:
            prices = []
            for seed in range(30):
                case = generate(seed, suite)
                self.assertEqual(case, generate(seed, suite))
                groups = tuple(tuple(reversed(g)) for g in reversed(case.groups))
                price = optimum(case)
                self.assertEqual(price, optimum(case._replace(groups=groups)))
                prices.append(price)
            self.assertTrue(any(x.denominator > 1 for x in prices))

    def test_small_coefficients_against_half_unit_grid(self):
        # With entries in {-1, 0, 1}, every nonzero determinant is ±1 or ±2.
        rows = [((a, b, k),) for a, b, k in product((-1, 1), (-1, 1), (-1, 1, 2))]
        for left, right in product(rows, repeat=2):
            case = Case(3, 3, 0, 1, (4, 1, 2), ((left, right),))
            prices = [
                4 * x + y + 2 * max(x, y + 2)
                for x, y in product(range(7), repeat=2)
                if any(a * x + b * y >= 2 * k for ((a, b, k),) in (left, right))
            ]
            if prices:
                self.assertEqual(optimum(case), Fraction(min(prices), 2))
            else:
                with self.assertRaises(ValueError):
                    optimum(case)

    def test_reject_unknown_suite(self):
        with self.assertRaisesRegex(ValueError, "affine"):
            generate(1, "unknown")
