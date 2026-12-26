import unittest
from fractions import Fraction
from itertools import product

from check_proportions import (
    Problem,
    cost,
    distribute,
    exhaustive,
    generate,
    lower,
    mps,
)


class ProportionChecks(unittest.TestCase):
    def test_rounding_against_all_load_vectors(self):
        for parts in ([3, 2, 3], [1, 1, 7, 7], [1, 2, 4, 1]):
            d = sum(parts)
            for total in range(10):
                loads, error = distribute(parts, total)
                oracle = min(
                    sum(abs(q * d - p * total) for q, p in zip(z, parts, strict=True))
                    for z in product(range(total + 1), repeat=len(parts))
                    if sum(z) == total
                )
                self.assertEqual(sum(loads), total)
                self.assertEqual(error, oracle)

    def test_positive_optimum_and_feasible_witness(self):
        for seed in range(20):
            p, x = generate(seed, 3, 6, True)
            self.assertGreater(lower(p), 0)
            self.assertEqual(cost(p, x), lower(p))
            self.assertEqual(exhaustive(p), lower(p))

    def test_wrong_parity(self):
        for p in (
            Problem([4, 3, 1], [1] * 3, [[1, 4, 7]]),
            Problem([1, 1, 2], [1] * 3, [[2, 6, 4]]),
        ):
            with self.assertRaises(ValueError):
                lower(p)

    def test_ordinarily_balanced_case(self):
        p = Problem([2, 4, 2], [1] * 3, [[2, 3, 4], [4, 4, 3], [8, 6, 2]])
        self.assertEqual(exhaustive(p), Fraction(0))
        self.assertIsNone(cost(p, [1, 1, 1]))
        texts = [mps(p, arg) for arg in ("original", "reverse", "112233")]
        self.assertEqual(len(set(texts)), 3)
        for text in texts:
            self.assertEqual(sorted(text.splitlines()), sorted(texts[0].splitlines()))


if __name__ == "__main__":
    unittest.main()
