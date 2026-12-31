# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_local_costs as costs
import check_stock_bands as bands
from check_milp_forms import generated
from test_compare_known_milp import KnownOptimum


class StockBands(KnownOptimum):
    def test_integer_frontier_matches_optimizations_in_the_written_units(self):
        for suite in bands.SUITES:
            for seed in range(32462, 32466):
                with self.subTest(suite=suite, seed=seed):
                    example = bands.generate(seed, suite)
                    self.assertEqual(example, bands.generate(seed, suite))
                    value = bands.optimum(example)
                    self.assertEqual(value is None, bool(seed % 2))
                    self.assert_highs_optimum(bands.mps(example, seed), value)

    def test_overlapping_groups_match_independent_milps(self):
        for suite in costs.SUITES:
            for seed in range(9481, 9484):
                with self.subTest(suite=suite, seed=seed):
                    example = costs.generate(seed, suite)
                    self.assert_highs_optimum(
                        costs.mps(example, seed), costs.optimum(example)
                    )

    def test_both_statuses_survive_input_selection(self):
        inputs = list(generated(80441, 2, "stock-bands"))
        self.assertEqual(len(inputs), 2 * len(bands.SUITES))
        for case, exact in inputs:
            name, suite, seed = case["name"].split("-")
            self.assertEqual(name, "stock_bands")
            model = bands.generate(int(seed), suite)
            self.assertEqual(case["original"], bands.mps(model))
            value = bands.optimum(model)
            if value is None:
                self.assertEqual((exact["status"], exact["objective"]), ("inf", ""))
            else:
                self.assertEqual((exact["status"], float(exact["objective"])), ("opt", value))


if __name__ == "__main__":
    unittest.main()
