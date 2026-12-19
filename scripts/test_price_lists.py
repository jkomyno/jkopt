"""Small exact checks for graph cuts and integrated subgradients."""

import unittest
from itertools import product

import numpy as np
from price_lists import at, capacitated, check, decode, lift, radius_ref, repair, trace


class Tests(unittest.TestCase):
    def test_graphs(self):
        rng = np.random.default_rng(8149)
        for trial in range(120):
            n = int(rng.integers(2, 7))
            i = np.arange(n)
            u = np.r_[i, i, rng.integers(n, size=n)]
            v = np.r_[(i + 1) % n, (i - 1) % n, rng.integers(n, size=n)]
            c = rng.integers(0, 8, size=len(u))
            b = rng.integers(-4, 5, size=n)
            b[-1] = -sum(b[:-1])
            L = np.sort(np.c_[np.zeros(n, dtype=int), rng.integers(8, size=(n, 2))])
            p = decode(u, v, c, b, L)
            best = max(
                b @ q for t in product(*L) if np.all((q := np.array(t))[u] - q[v] <= c)
            )
            self.assertEqual(b @ p, best, trial)
            q, x, _ = repair(u, v, c, b, p)
            check(u, v, c, b, q, x)
            z = trace(u, v, c, b, p)
            self.assertEqual(q @ b, z[0], trial)
            T = z[1]
            for t in range(T + 2):
                self.assertEqual(at(z, t), radius_ref(u, v, c, b, p, t), (trial, t))
            self.assertEqual(
                z[2], sum(2 * z[0] - at(z, t) - at(z, t + 1) for t in range(T)), trial
            )
            self.assertEqual(np.abs(z[3]).sum(), 2 * (z[0] - p @ b), trial)
            for y in [q, p * 0, p + 7, (q + p) // 2]:
                other = trace(u, v, c, b, y)
                self.assertGreaterEqual(other[2], z[2] + 2 * (y - p) @ z[3], trial)
                if z[4]:
                    slope = z[4][-1][2]
                    self.assertGreaterEqual(
                        (other[1] - T) * slope, (y - p) @ z[7], trial
                    )

    def test_capacity(self):
        rng = np.random.default_rng(433)
        for trial in range(120):
            n = int(rng.integers(2, 5))
            u = rng.integers(n, size=6)
            v = rng.integers(n, size=6)
            c = rng.integers(-3, 4, size=6)
            capacity = rng.integers(0, 5, size=6)
            x = rng.integers(0, capacity + 1)
            b = np.zeros(n, dtype=np.int64)
            np.add.at(b, u, x)
            np.add.at(b, v, -x)
            p = rng.integers(-7, 8, size=n)
            z = capacitated(u, v, c, b, p, capacity)

            def value(y, b=b, capacity=capacity, u=u, v=v, c=c):
                return b @ y - capacity @ np.maximum(y[u] - y[v] - c, 0)

            self.assertEqual(value(z[5]), z[0], trial)
            self.assertEqual(np.abs(z[3]).sum(), 2 * (z[0] - value(p)), trial)
            for k in range(4):
                best = max(value(p + dh) for dh in product(range(k + 1), repeat=n))
                self.assertEqual(at(z, k), best, trial)
            other = rng.integers(-9, 10, size=n)
            y = capacitated(u, v, c, b, other, capacity)
            self.assertGreaterEqual(y[2], z[2] + 2 * (other - p) @ z[3], trial)
            d = 4
            big = capacitated(u, v, c * d, b, p, capacity)
            phases = [capacitated(u, v, c, b, (p + h) // d, capacity) for h in range(d)]
            for k in range(8):
                self.assertEqual(sum(at(r, k) for r in phases), at(big, k * d), trial)
            mass = int(lift(u, v, c * d, b, p, capacity)[3].clip(min=0).sum())
            extra = d * sum(r[2] for r in phases) - big[2]
            self.assertTrue(0 <= extra <= mass * d * d // 4, trial)

    def test_degenerate(self):
        u = np.array([0, 1])
        v = u[::-1]
        b = np.array([0, 0])
        self.assertEqual(trace(u, v, u, b, b)[:3], (0, 0, 0))
        with self.assertRaises(ValueError):
            trace(u, v, u, b, np.array([2, 0]))
        with self.assertRaises(ValueError):
            trace(u, v, u, np.array([1, 0]), b)
        with self.assertRaises(ValueError):
            trace(u[:1], v[:1], u[:1], np.array([-1, 1]), b)


if __name__ == "__main__":
    unittest.main()
