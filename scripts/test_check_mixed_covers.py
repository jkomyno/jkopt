# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from itertools import product

from check_mixed_covers import Cover, generate, mps, optimum
from compare_known_milp import highs_objective
from test_compare_known_milp import KnownOptimum


class MixedCoverChecks(KnownOptimum):
    def test_quarter_grid_suffices_for_three_columns(self):
        for a, b, c, d, e, f, g, h, i in product(range(2), repeat=9):
            det = a * (e * i - h * f) - b * (d * i - f * g) + c * (d * h - e * g)
            self.assertLessEqual(abs(det), 2)
        # One binary and a triangle with a quarter on every vertex.
        case = Cover(1, 3, [(1, 0, 2), (0, 3, 1), (0, 5, 1), (0, 6, 1)])
        self.assertEqual(optimum(case), 1.75)
        self.assert_highs_optimum(mps(case), 1.75, places=8)
        with self.assertRaises(ValueError):
            optimum(case._replace(divisible=4))
        with self.assertRaises(ValueError):
            optimum(case._replace(rows=[(1, 0, 3)]))

    def test_wide_models_do_not_use_the_small_oracle(self):
        for suite in ("clusters", "linked", "scattered", "wide"):
            case = generate(429073, suite)
            with self.assertRaises(ValueError):
                optimum(case)
            self.assertGreater(case.divisible, 3)
            if suite == "wide":
                self.assertGreater(case.binary, 32)
                self.assertLessEqual(case.binary + case.divisible, 64)
                self.assertAlmostEqual(
                    highs_objective(mps(case)), highs_objective(mps(case, "reverse"))
                )
            if suite == "clusters":
                for _, mask, _ in case.rows:
                    blocks = sum(
                        bool(mask & (7 << i)) for i in range(0, case.divisible, 3)
                    )
                    self.assertLessEqual(blocks, 1)

    def test_mixed_demands_against_an_independent_solver(self):
        for suite in ("blocks", "irregular", "halves"):
            for i, order in enumerate(("original", "reverse", "312718")):
                c = generate(52851 + i, suite)
                self.assert_highs_optimum(mps(c, order), optimum(c), places=8)


if __name__ == "__main__":
    unittest.main()
