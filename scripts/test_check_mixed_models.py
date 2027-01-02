# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
from fractions import Fraction
from unittest import main

from check_mixed_models import Model, cases, generate, mps, optimum
from compare_known_milp import highs_objective
from test_compare_known_milp import KnownOptimum


class MixedModels(KnownOptimum):
    def test_fractional_vertex_and_cut_off_integer_slice(self):
        # x = 1 is excluded. At x = 0 the optimum uses y = z = 1/3.
        model = Model(
            [(0, 1), (-1, 3), (-1, 2)],
            [-12, -1, -1],
            [([1, 0, 0], 2), ([0, 1, 2], 4), ([0, 2, 1], 4)],
            1,
        )
        self.assertEqual(optimum(model), Fraction(-2, 3))

    def test_boxes_alone_and_a_singleton_intersection(self):
        model = Model([(-2, 0), (1, 4), (-3, -1)], [3, 5, -1], [], 1)
        self.assertEqual(optimum(model), 0)
        fixed = model._replace(rows=[([0, -1, 1], -28)])
        self.assertEqual(optimum(fixed), 17)

    def test_a_feasible_relaxation_can_have_no_integer_slice(self):
        seen = set()
        for seed in range(32):
            model = generate(seed, "fractional")
            price = optimum(model, allow_empty=True)
            seen.add(price is None)
            if price is None:
                with self.assertRaisesRegex(ValueError, "lost planted point"):
                    optimum(model)
            for order in ["original", 68291]:
                self.assert_highs_optimum(mps(model, order), None if price is None else float(price))
        self.assertEqual(seen, {False, True})

    def test_changed_coordinates_preserve_the_integer_lattice_and_objective(self):
        seen = set()
        for seed, model, price in cases("rebased", 62815, 32):
            expected = optimum(generate(seed, "fractional"), allow_empty=True)
            self.assertEqual(expected, price)
            seen.add(price is None)
            with self.assertRaises(ValueError):
                optimum(model)
            for order in ["original", 11238]:
                text = mps(model, order)
                self.assertEqual(text.count(" FR b "), 2)
                self.assert_highs_optimum(text, price)
        self.assertEqual(seen, {False, True})

    def test_diverse_references_keep_domains_and_objectives(self):
        for seed in range(10):
            model = generate(seed, "diverse")
            self.assertTrue(8 <= model.integers <= 24)
            text = mps(model)
            self.assertEqual(text.count(" LI b "), model.integers)
            self.assertEqual(text.count(" LO b "), len(model.boxes) - model.integers)
            self.assert_highs_optimum(mps(model, 971), highs_objective(text))
        with self.assertRaises(ValueError):
            optimum(model._replace(integers=len(model.boxes)))

    def test_reference_survives_reordering_and_signed_row_scaling(self):
        for suite in ("independent", "mixed"):
            for seed in range(12):
                model = generate(seed, suite)
                expected = optimum(model)
                for order in ["original", "reverse", 9108]:
                    self.assert_highs_optimum(mps(model, order), float(expected))


if __name__ == "__main__":
    main()
