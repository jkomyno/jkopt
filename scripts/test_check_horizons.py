import unittest
from fractions import Fraction
from random import Random

import check_horizons as line
import check_milp_forms as forms
from check_setup_prices import schedule
from check_shared_lots import Stage
from test_compare_known_milp import KnownOptimum


class HorizonPrices(KnownOptimum):
    def test_supply_matches_all_subsets_with_rational_tolls(self):
        rng = Random(863017)
        for n in range(2, 11):
            for _ in range(24):
                path = tuple(
                    Stage(
                        rng.randrange(4), 3 * n, 3 * n, rng.randrange(9),
                        rng.randrange(5), rng.randrange(3), rng.randrange(4),
                    )
                    for _ in range(n)
                )
                prices = tuple(Fraction(rng.randrange(9), rng.randint(1, 7)) for _ in path)
                expected = schedule(path, prices)[0]
                self.assertEqual(line.supply(path, prices)[0], expected)
                self.assertEqual(line.supply(path, prices, rng)[0], expected)

    def test_seeded_families_repeat_and_hide_the_witness(self):
        for size in line.SIZES:
            pairs = list(forms.generated(274019, 1, "ties-" + size))
            self.assertEqual(len(pairs), len(line.KINDS))
            for kind, (case, _) in zip(line.KINDS, pairs, strict=True):
                example = line.generate(274019, f"{size}-{kind}")
                self.assertEqual(line.optimum(example), int(case["objective"]))
                self.assertEqual(case["original"], line.mps(example._replace(orders=())))
                self.assertEqual(example, line.generate(274019, f"{size}-{kind}"))

    def test_small_projections_with_highs(self):
        # Keep every date and all private limits. Give the first two
        # products a line that exactly fits their charged schedules.
        for family in (*line.SUITES, "short-lots", "short-units", "short-zero"):
            for seed in (47531, 47532):
                e = line.generate(seed, family)
                line.optimum(e)
                rows = tuple(row[:2] for row in e.plan.stages)
                orders = e.orders[:2]
                _, capacity, _ = line.joint(rows, e.prices, orders)
                plan = e.plan._replace(stages=rows, capacity=capacity)
                example = e._replace(plan=plan, orders=orders)
                with self.subTest(family=family, seed=seed):
                    self.assert_highs_optimum(line.mps(example, seed), line.optimum(example))

    def test_reject_incomplete_or_infeasible_witnesses(self):
        e = line.generate(431702, "short-units")
        with self.assertRaisesRegex(ValueError, "one schedule"):
            line.optimum(e._replace(orders=e.orders[:-1]))
        capacity = list(e.plan.capacity)
        t = next(i for i, p in enumerate(e.prices) if p)
        capacity[t] += 1
        with self.assertRaisesRegex(ValueError, "unused unit"):
            line.optimum(e._replace(plan=e.plan._replace(capacity=tuple(capacity))))
        broken = (tuple(0 for _ in e.prices), *e.orders[1:])
        with self.assertRaisesRegex(ValueError, "storage limit"):
            line.optimum(e._replace(orders=broken))
        with self.assertRaisesRegex(ValueError, "invalid line prices"):
            line.optimum(e._replace(prices=(-1, *e.prices[1:])))

    def test_a_feasible_but_more_expensive_plan_cannot_certify_a_bound(self):
        path = ((Stage(0, 3, 3, 1, 0, 2, 0),), (Stage(2, 3, 0, 1, 0, 0, 0),))
        with self.assertRaisesRegex(ValueError, "price bound"):
            line.joint(path, (0, 0), ((2, 0),))


if __name__ == "__main__":
    unittest.main()
