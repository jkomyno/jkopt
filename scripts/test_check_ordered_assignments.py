# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_ordered_assignments import generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class OrderedAssignments(KnownOptimum):
    def test_equal_orders_allow_a_cheaper_disconnected_pair(self):
        for seed in range(5):
            case = generate(seed, "split")
            whole = optimum(case._replace(split=False))
            self.assertLess(optimum(case), whole)

    def test_input_orders_and_enumeration_agree_with_highs(self):
        for suite in ("dense", "sparse", "split"):
            case = generate(31276, suite)
            expected = optimum(case)
            original = mps(case)
            for order in ("original", "reverse", 83196):
                text = mps(case, order)
                self.assertEqual(sorted(original.splitlines()), sorted(text.splitlines()))
                self.assert_highs_optimum(text, expected)


if __name__ == "__main__":
    unittest.main()
