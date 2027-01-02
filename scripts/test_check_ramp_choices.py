# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Cross-check production profiles without using the profile recurrence."""

import unittest
from itertools import product

from check_milp_forms import generated
from check_ramp_choices import Option, PERMITS, SUITES, generate, mps, optimum, scaled
from test_compare_known_milp import KnownOptimum


def enumerate_plans(case):
    def visit(t, previous, occupied, used):
        if t == len(case):
            return 0
        period = case[t]
        best = 0
        for plan in product(*[(Option(0, 0), *group) for group in period.groups]):
            q = sum(option.amount for option in plan)
            if q > period.cap or (t and period.now * q > period.previous * previous + period.offset):
                continue
            if any(option.incoming & occupied for option in plan):
                continue
            permits = [o.permit for o in plan if o.permit]
            if len(set(permits)) < len(permits) or not used.isdisjoint(permits):
                continue
            reserved = 0
            for option in plan:
                reserved |= option.outgoing
            future = visit(t + 1, q, reserved, used.union(permits))
            best = max(best, sum(option.reward for option in plan) + future)
        return best

    return -visit(0, 0, 0, set())


class Ramps(KnownOptimum):
    def test_idle_actions_and_shared_equipment_match_exhaustive_search(self):
        for suite in SUITES:
            for seed in range(12905, 12913):
                case = tuple(
                    period._replace(groups=tuple(group[-2:] for group in period.groups[:2]))
                    for period in generate(seed, suite)[:3]
                )
                self.assertEqual(optimum(case), enumerate_plans(case))

    def test_mps_models_match_independent_integer_solves(self):
        for suite in SUITES:
            case = generate(388529, suite)[:3]
            self.assert_highs_optimum(mps(case), optimum(case))

    def test_nonconsecutive_permits_match_exhaustive_search_and_highs(self):
        for suite in PERMITS:
            periods = generate(198735, suite)
            reduced = tuple(
                p._replace(groups=tuple(group[:1] for group in p.groups[2:4]))
                for p in (periods[0], periods[1], periods[-2], periods[-1])
            )
            self.assertEqual(optimum(reduced), enumerate_plans(reduced))
            self.assert_highs_optimum(mps(reduced), optimum(reduced))
            self.assert_highs_optimum(mps(periods), optimum(periods))

    def test_output_units_change_at_every_ramp(self):
        for suite in SUITES:
            case = generate(388536, suite)[:3]
            changed = scaled(case, 51703)
            self.assertEqual(len({p.unit for p in changed}), len(case))
            self.assertNotEqual(mps(case), mps(changed))
            self.assert_highs_optimum(mps(changed), optimum(case))
        first = list(generated(479043, 1, "ramp-choices"))
        second = list(generated(479043, 1, "ramp-units"))
        self.assertEqual(len(second), len(SUITES))
        for (a, _), (b, _) in zip(first, second, strict=True):
            self.assertEqual(a["objective"], b["objective"])
            self.assertNotEqual(a["original"], b["original"])

    def test_generated_inputs_pair_each_seed_with_its_own_reference(self):
        cases = list(generated(479043, 1, "ramp-choices"))
        self.assertEqual(len(cases), len(SUITES))
        for (reference, _), suite in zip(cases, SUITES, strict=True):
            case = generate(479043, suite)
            self.assertEqual(reference["original"], mps(case))
            self.assertEqual(int(reference["objective"]), optimum(case))


if __name__ == "__main__":
    unittest.main()
