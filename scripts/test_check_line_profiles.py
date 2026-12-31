import unittest

import check_line_profiles as profiles
from check_milp_forms import generated
from test_compare_known_milp import KnownOptimum


class LineProfiles(KnownOptimum):
    def test_exact_prices_agree_with_solved_milps(self):
        for suite in profiles.SUITES:
            for seed in (50041, 50042):
                with self.subTest(suite=suite, seed=seed):
                    example = profiles.generate(seed, suite)
                    self.assertEqual(example, profiles.generate(seed, suite))
                    self.assert_highs_optimum(
                        profiles.mps(example, seed), profiles.optimum(example)
                    )

    def test_generated_inputs_match_the_priced_schedules(self):
        inputs = list(generated(41751, 1, "line-profiles"))
        self.assertEqual(len(inputs), len(profiles.SUITES))
        for (case, exact), suite in zip(inputs, profiles.SUITES, strict=True):
            example = profiles.generate(41751, suite)
            self.assertEqual(case["name"], f"line_profiles-{suite}-41751")
            self.assertEqual(case["original"], profiles.mps(example))
            self.assertEqual(float(exact["objective"]), profiles.optimum(example))

    def test_spare_capacity_at_a_positive_price_invalidates_the_proof(self):
        example = profiles.generate(81921, "isolated")
        capacity = list(example.plan.capacity)
        t = next(i for i, price in enumerate(example.prices) if price)
        capacity[t] += 1
        with self.assertRaises(ValueError):
            altered = example.plan._replace(capacity=capacity)
            profiles.optimum(example._replace(plan=altered))


if __name__ == "__main__":
    unittest.main()
