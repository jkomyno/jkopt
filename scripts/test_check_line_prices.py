import unittest

from check_line_prices import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class LinePrices(KnownOptimum):
    def test_integral_tolls_prove_the_independent_milp_optimum(self):
        for suite in SUITES:
            for seed in range(9561, 9565):
                example = generate(seed, suite)
                self.assert_highs_optimum(mps(example, seed), optimum(example))

    def test_invalid_prices_or_extra_capacity_discard_the_proof(self):
        example = generate(562, "finite")
        changed = list(example.plan.capacity)
        t = next(i for i, p in enumerate(example.prices) if p)
        changed[t] += 1
        with self.assertRaises(ValueError):
            optimum(example._replace(plan=example.plan._replace(capacity=changed)))
        with self.assertRaises(ValueError):
            optimum(example._replace(prices=(-1,) * len(changed)))


if __name__ == "__main__":
    unittest.main()
