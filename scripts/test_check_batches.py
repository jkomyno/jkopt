# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from check_batches import Case, Machine, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class BatchChecks(KnownOptimum):
    def test_changeover_of_the_last_product_is_free(self):
        machine = Machine(12, (3, 2), (4, 1), (4, 6))
        # Producing four ordinary units before the order takes 8 + 1 + 3.
        self.assertEqual(optimum(Case((machine,), 1)), -5)
        limited = machine._replace(limits=(4, 2))
        self.assertEqual(optimum(Case((limited,), 1)), -4)

    def test_orders_preserve_all_lines(self):
        case = generate(540371, "limited")
        texts = [mps(case, key) for key in ("original", "reverse", "623301")]
        self.assertEqual(len(set(texts)), 3)
        for text in texts:
            self.assertEqual(sorted(text.splitlines()), sorted(texts[0].splitlines()))

    def test_generated_optima_in_independent_mps_solver(self):
        for i, key in enumerate(("original", "reverse", "41711")):
            for suite in ("ordinary", "limited"):
                case = generate(42001 + i, suite)
                self.assert_highs_optimum(mps(case, key), optimum(case), places=8)


if __name__ == "__main__":
    unittest.main()
