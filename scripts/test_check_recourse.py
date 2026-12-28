# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_recourse import Routes, generate, mps
from compare_known_milp import highs_objective


class RecourseChecks(unittest.TestCase):
    def test_numeric_reference_preserves_fractional_flows(self):
        # The cheap route can take 1.5 units. Its setup and the cost of
        # supplying the remaining half together cost 2.5.
        model = Routes(
            {"d": ("E", 2), "cap": ("L", 0)},
            {
                "u": {"d": 1, "cap": 2},
                "v": {"d": 1, "obj": 3},
                "s": {"obj": 1, "cap": -3},
            },
            {"s": None},
            1,
            0,
            0,
        )
        self.assertAlmostEqual(highs_objective(mps(model)), 2.5)

    def test_changing_order_preserves_the_reference(self):
        for suite in ("mixed", "split"):
            for seed in range(9, 12):
                model = generate(seed, suite)
                self.assertEqual(model, generate(seed, suite))
                original = highs_objective(mps(model))
                for order in ("reverse", 683522):
                    self.assertAlmostEqual(highs_objective(mps(model, order)), original)


if __name__ == "__main__":
    unittest.main()
