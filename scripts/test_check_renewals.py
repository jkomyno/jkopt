# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from fractions import Fraction

from check_renewals import Case, Class, Period, generate, mps, optimum, shortage, transitions
from test_compare_known_milp import KnownOptimum


class RenewalChecks(KnownOptimum):
    def test_sell_retire_and_pay_setup_once(self):
        equipment = Class((2,), 6, (1, 2), (7, 5), 10, 4, 2)
        choices = {stock: (bill, cap) for stock, bill, cap in transitions(equipment, (2, 1))}
        self.assertEqual(len(choices), 9)
        self.assertEqual(choices[0, 0], (-19, 0))
        self.assertEqual(choices[0, 2], (-1, 12))
        self.assertEqual(choices[2, 1], (16, 18))

    def test_shortage_respects_both_local_limits(self):
        period = Period(7, 4, 5, (10, 3), 9)
        self.assertIsNone(shortage(period, 4, 6))
        self.assertEqual(shortage(period, 2, 0), 29)
        self.assertEqual(shortage(period, 4, 2), 3)
        self.assertEqual(shortage(period, 2, 5), 20)
        self.assertEqual(shortage(period, 7, 0), 0)

    def test_paying_to_keep_an_unsold_unit(self):
        item = Class((1,), 4, (1, 2), (3, 1), 20, 2, 1)
        p = Period(7, 5, 0, (9, 2), 5)
        # Keep the first item, sell the second. Both expire in
        # period two and neither period can fund a new unit.
        case = Case((item, item), (p, p))
        self.assertEqual(optimum(case), Fraction(9 * (3 + 7), 64))

    def test_binary_shortage_can_rule_out_an_otherwise_affordable_period(self):
        period = Period(7, 4, 5, (10, 3), 9, 1)
        self.assertIsNone(shortage(period, 2, 0))
        self.assertEqual(shortage(period, 3, 0), 19)

    def test_orders_preserve_all_lines(self):
        case = generate(971504, "longer")
        texts = [mps(case, key) for key in ("original", "reverse", "111111")]
        self.assertEqual(len(set(texts)), 3)
        for text in texts:
            self.assertEqual(sorted(text.splitlines()), sorted(texts[0].splitlines()))

    def test_generated_optima_in_independent_mps_solver(self):
        for i, key in enumerate(("original", "reverse", "33151")):
            for suite in ("small", "longer", "capped", "ageing"):
                case = generate(971501 + i, suite)
                self.assert_highs_optimum(mps(case, key), optimum(case), places=8)


if __name__ == "__main__":
    unittest.main()
