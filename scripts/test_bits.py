"""Generated reconstruction, width, and rounding controls for the LP prototype."""

import itertools
import random
import unittest
from fractions import Fraction as F
from math import prod

from bit_archive import decode, encode
from bit_cascade import substitute
from bit_cost import crt_dot, divide, dual_bound, frontier, interval, isolate
from bit_moves import candidates, directions, precision_budget, reduce_pair
from bit_recovery import backsolve, clock, echelon, face, feasible, pack


class BitTests(unittest.TestCase):
    def test_reciprocal(self):
        for bits in range(1, 10):
            for d in range(1, 129):
                for n in range(1 << bits):
                    self.assertEqual(divide(n, d, bits), n // d, (n, d, bits))
        for n in (-31, -1, 0, 1, 31):
            for d in range(1, 31):
                for k in (0, 8, 64):
                    l, u = interval(F(n, d), k)
                    self.assertTrue(
                        l * d <= n * (1 << k) <= u * d and u - l <= 1, (n, d, k)
                    )

    def test_substitute(self):
        rows = [({0: 3, 1: -2}, 0), ({1: 5}, 1), ({0: 15}, 2)]
        for order in itertools.permutations(rows):
            basis = substitute(order, clock() + 1)
            self.assertEqual(backsolve(basis, [0, 0]), [F(2, 15), F(1, 5)])
        with self.assertRaises(ValueError):
            substitute(rows + [({0: 1}, 0)], clock() + 1)

    def test_chain(self):
        primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
        eq = [({0: 1}, 1)] + [({i + 1: p, i: -1}, 0) for i, p in enumerate(primes)]
        n = len(eq)
        x = backsolve(echelon(eq, clock() + 1), [0] * n)
        z, d = pack(x)
        self.assertEqual(d, prod(primes))
        self.assertGreater(d.bit_length(), 64)
        self.assertEqual(x[-1], F(1, d))
        rows = [(a, b, b) for a, b in eq]
        self.assertTrue(feasible(rows, z, d))
        self.assertEqual(list(directions(rows, z, d, clock() + 1)), [])
        for k in (8, 32, 64, 128):
            self.assertFalse(feasible(rows, [round(t * (1 << k)) for t in x], 1 << k))

    def test_dual_interval(self):
        for a, b, c in itertools.product(range(-3, 4), repeat=3):
            problem = ({0: c}, 7, [({0: a}, -8, 8)], [(-2, 2)])
            lower = dual_bound(problem, [b], 3, 4)
            self.assertLessEqual(lower, 7 - 2 * abs(c), (a, b, c))
        problem = ({0: 1}, 0, [({0: 3}, 1, 1)], [(None, None)])
        self.assertIsNone(dual_bound(problem, [1], 3, 64))
        self.assertEqual(isolate(F(3, 10), F(34, 100), 4), F(1, 3))
        self.assertIsNone(isolate(F(0), F(1, 4), 2))

    def test_grid(self):
        a = [{0: 2, 1: -5}, {0: 1, 1: 3}]
        bits = precision_budget(a, [F(1, 7), F(1, 30)], [1, 2])
        for signs in itertools.product([-1, 1], repeat=2):
            for i, s in enumerate([F(1, 7), F(1, 30)]):
                self.assertLessEqual(
                    abs(
                        sum(
                            F(sgn * v[i], 2 << b)
                            for sgn, v, b in zip(signs, a, bits, strict=True)
                        )
                    ),
                    s,
                )
        self.assertIsNone(precision_budget(a, [F(0), F(1, 30)], [1, 2]))
        self.assertEqual(reduce_pair({0: 9, 1: 1}, {0: 1}), {1: 1})
        problem = ({}, 0, [({0: 1, 1: 1}, 1, 1)], [(0, 1), (0, 1)])
        p = {"x": [11, 26], "dx": 37, "y": [0], "dy": 1}
        variants = list(candidates(problem, p, clock() + 1))
        self.assertTrue(variants)
        for _, q, _, _ in variants:
            self.assertTrue(feasible(face(problem, [0], 1), q["x"], q["dx"]))

    def test_generated(self):
        rng = random.Random(310)
        for _ in range(120):
            n = rng.randrange(1, 50)
            d = rng.randrange(1, 2**120)
            x = [rng.choice([0, rng.randrange(-d, d)]) for _ in range(n)]
            a = {j: rng.randrange(-(2**20), 2**20) for j in range(n)}
            self.assertEqual(crt_dot(a, x), sum(t * x[j] for j, t in a.items()))
            for local in (False, True):
                data = iter(encode(x, d, local))
                self.assertEqual(decode(data, n), [F(t, d) for t in x])
                self.assertIsNone(next(data, None))
        self.assertEqual(frontier([(3, 4), (2, 5), (3, 5), (3, 4)]), [0, 1, 3])


if __name__ == "__main__":
    unittest.main()
