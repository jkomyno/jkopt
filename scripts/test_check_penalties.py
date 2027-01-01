# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from itertools import permutations, product

import check_penalties as penalties
from check_milp_forms import generated
from test_compare_known_milp import KnownOptimum


class PenalizedRows(KnownOptimum):
    def test_integer_vertices_for_two_weights_and_a_threshold(self):
        normals = [(a, b, -1) for a, b in product(range(2), repeat=2)]
        normals.extend(((1, 0, 0), (0, 1, 0), (0, 0, 1)))
        for (a, b, c), (d, e, f), (g, h, i) in permutations(normals, 3):
            det = a * (e * i - f * h) - b * (d * i - g * f) + c * (d * h - e * g)
            self.assertLessEqual(abs(det), 1)

    def test_group_price_requires_an_attaining_point(self):
        for suite in penalties.GROUPS:
            case = penalties.generate(756132, suite)
            with self.assertRaises(ValueError):
                penalties.optimum(case._replace(lower=case.lower + 1))

    def test_permuted_models_match_both_reference_methods(self):
        for panel, suites in (
            ("penalty-small", penalties.SMALL),
            ("penalty-groups", penalties.GROUPS),
        ):
            for seed in range(261927, 261931):
                batch = generated(seed, 1, panel)
                for (ref, _), suite in zip(batch, suites, strict=True):
                    with self.subTest(suite=suite, seed=seed):
                        case = penalties.generate(seed, suite)
                        self.assertEqual(ref["original"], penalties.mps(case))
                        self.assert_highs_optimum(penalties.mps(case, seed + 5), ref["objective"])


if __name__ == "__main__":
    unittest.main()
