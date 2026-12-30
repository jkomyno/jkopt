# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_depots import Distribution, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class DepotChecks(KnownOptimum):
    def test_two_trips_can_share_the_opening_cost(self):
        prices = {(0, 2): 5, (2, 0): 2, (1, 2): 1, (2, 1): 3}
        case = Distribution([1, 1], [1, 1], [10], [[1, 2]], [prices, prices])
        self.assertEqual(optimum(case), 24)
        self.assert_highs_optimum(mps(case), 24, places=8)

    def test_insufficient_capacity(self):
        case = generate(7197, "dense")
        with self.assertRaises(ValueError):
            optimum(case._replace(capacity=[0] * len(case.costs)))

    def test_generated_inputs_match_an_independent_mps_solver(self):
        for suite in ("dense", "sparse", "dense-reserves", "sparse-reserves"):
            for i, order in enumerate(("original", "reverse", "703581")):
                case = generate(35108 + i, suite)
                if case.reserves:
                    base = generate(35108 + i, suite.removesuffix("-reserves"))
                    self.assertEqual(case._replace(reserves=False), base)
                    self.assertIn("reserve0_0", mps(case, order))
                self.assert_highs_optimum(mps(case, order), optimum(case), places=8)


if __name__ == "__main__":
    unittest.main()
