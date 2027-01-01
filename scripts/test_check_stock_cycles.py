# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from fractions import Fraction

import check_cyclic_inventory as small
from check_milp_forms import generated
from check_stock_cycles import EXCLUSIVE, SIGNED, SPLIT, SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class StockCycles(KnownOptimum):
    def test_all_stock_vectors_agree_with_dense_transitions(self):
        for seed in range(93316, 93348):
            for suite in ("direct", "rebates", "credits"):
                case = generate(seed, suite)
                self.assertEqual(optimum(case), small.optimum(case.model))

    def test_rotated_copies_retain_price_changes(self):
        for suite in ("paired", "offset"):
            case = generate(39927, suite)
            for a, b in zip(case.model.cycles[::2], case.model.cycles[1::2], strict=True):
                change = sum(p.unit for p in b) - sum(p.unit for p in a)
                self.assertEqual(change, 1 / 8 if suite == "offset" else 0)

    def test_split_bills_preserve_costs_with_exact_binary_inputs(self):
        for suite, original in SPLIT.items():
            case = generate(819207, suite)
            before = generate(819207, original)
            self.assertEqual(optimum(case), optimum(before))
            terms = {}
            for line in mps(case).split("COLUMNS\n")[1].split("RHS\n")[0].splitlines():
                col, row, value = line.split()
                terms.setdefault(col, {})[row] = Fraction(float(value))
            price = terms.pop("bill")["obj"]
            rounded = 0
            for column in terms.values():
                rate = -column["cost"]
                exact = price * rate
                self.assertEqual(exact + column["obj"], rate)
                rounded += Fraction(float(exact)) != exact
            self.assertGreater(rounded, 0)

    def test_every_panel_matches_independent_integer_solutions(self):
        for panel, kinds in (
            ("stock-cycles", SUITES),
            ("supplier-choices", EXCLUSIVE),
            ("stock-incentives", SIGNED),
            ("split-bills", SPLIT),
        ):
            examples = list(generated(4229, 1, panel))
            self.assertEqual(len(examples), len(kinds))
            for (reference, _), suite in zip(examples, kinds, strict=True):
                with self.subTest(suite=suite):
                    case = generate(4229, suite)
                    self.assertEqual(reference["original"], mps(case))
                    self.assert_highs_optimum(mps(case, 12926), float(reference["objective"]))


if __name__ == "__main__":
    unittest.main()
