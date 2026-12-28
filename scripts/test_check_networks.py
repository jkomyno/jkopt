# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_networks import Network, generate, mps, optimum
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
        self.assertAlmostEqual(optimum(model), expected, places=8)

    def test_independent_cycle_costs_survive_reordering(self):
        for i, order in enumerate(("original", "reverse", 78143)):
            model = generate(48090 + i, "cycle")
            self.assert_highs_optimum(mps(model, order), optimum(model), places=8)


if __name__ == "__main__":
    unittest.main()
