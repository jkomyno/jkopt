# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
from fractions import Fraction
from unittest import main

from check_mixed_models import Model, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class MixedModels(KnownOptimum):
    def test_fractional_vertex_and_cut_off_integer_slice(self):
        # x = 1 is excluded. At x = 0 the optimum uses y = z = 1/3.
        model = Model(
            [(0, 1), (-1, 3), (-1, 2)],
            [-12, -1, -1],
            [([1, 0, 0], 2), ([0, 1, 2], 4), ([0, 2, 1], 4)],
        )
        self.assertEqual(optimum(model), Fraction(-2, 3))

    def test_boxes_alone_and_a_singleton_intersection(self):
        model = Model([(-2, 0), (1, 4), (-3, -1)], [3, 5, -1], [])
        self.assertEqual(optimum(model), 0)
        fixed = model._replace(rows=[([0, -1, 1], -28)])
        self.assertEqual(optimum(fixed), 17)

    def test_reference_survives_reordering_and_signed_row_scaling(self):
        for suite in ("independent", "mixed"):
            for seed in range(12):
                model = generate(seed, suite)
                expected = optimum(model)
                for order in ["original", "reverse", 9108]:
                    self.assert_highs_optimum(mps(model, order), float(expected))


if __name__ == "__main__":
    main()
