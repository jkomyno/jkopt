# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_networks import CYCLES, Network, generate, mps, optimum, route
from test_compare_known_milp import KnownOptimum


class PeakRoutingChecks(KnownOptimum):
    def test_uniform_directed_cycle(self):
        for n in range(3, 8):
            model = Network([[int(u != v) for u in range(n)] for v in range(n)], 1, n)
            self.assertEqual(optimum(model), n * (n - 1) // 2)

    def test_last_degree_row_is_forced(self):
        # The last row is continuous but its entries are fixed by the
        # integral residual column sums. Compare a numerical optimum
        # against an exhaustive search with every row integral.
        model = Network(
            [[0, 8, 14, 11], [14, 0, 7, 14], [15, 3, 0, 14], [11, 11, 2, 0]], 1, 3
        )
        expected = optimum(model._replace(whole=4))
        self.assertEqual(optimum(model), expected)
        self.assert_highs_optimum(mps(model), expected, places=8)

    def test_isolated_pairs_and_idle_senders(self):
        demand = [[0, 9, 0, 0], [9, 0, 0, 0], [0, 0, 0, 8], [0, 0, 8, 0]]
        model = Network(demand, 1, 3)
        self.assertEqual(optimum(model), 9)
        self.assertIsNone(route((1, 0, 3, 2), [(2, 0, 1)]))
        self.assert_highs_optimum(mps(model), 9)
        idle = Network([[0] * 4 for _ in range(4)], 1, 4)
        self.assertEqual(optimum(idle), 0)
        self.assert_highs_optimum(mps(idle), 0)

    def test_generated_designs_agree_with_separate_solver(self):
        for suite in CYCLES:
            for seed in range(14105, 14108):
                with self.subTest(suite=suite, seed=seed):
                    case = generate(seed, suite)
                    self.assert_highs_optimum(mps(case, seed), optimum(case))

    def test_independent_cycle_costs_survive_reordering(self):
        for i, order in enumerate(("original", "reverse", 78143)):
            model = generate(48090 + i, "cycle")
            self.assert_highs_optimum(mps(model, order), optimum(model), places=8)


if __name__ == "__main__":
    unittest.main()
