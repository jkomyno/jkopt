import unittest
from fractions import Fraction

import check_line_prices as stock
import check_setup_prices as menu
from test_compare_known_milp import KnownOptimum


class SetupPrices(KnownOptimum):
    def test_all_subsets_match_inventory_enumeration_at_fixed_prices(self):
        for suite in ("scarce", "ties"):
            for seed in range(98201, 98213):
                model, prices = stock.generate(seed, suite)
                fractions = tuple(Fraction(t + 2, 7) for t in range(len(prices)))
                for path in zip(*model.stages, strict=True):
                    for tolls in (prices, fractions):
                        self.assertEqual(
                            menu.schedule(path, tolls)[0], stock.priced(path, tolls)[0]
                        )

    def test_original_mps_with_independent_solver(self):
        for suite in menu.SUITES:
            for seed in (32217, 32218):
                e = menu.generate(seed, suite)
                self.assertEqual(e, menu.generate(seed, suite))
                menu.optimum(e)
                rows = tuple(row[:3] for row in e.plan.stages)
                _, usage = menu.joint(rows, e.prices)
                q = e._replace(plan=e.plan._replace(stages=rows, capacity=usage))
                self.assert_highs_optimum(menu.mps(q, seed), menu.optimum(q))

    def test_require_the_arc_and_line_hypotheses(self):
        e = menu.generate(831162, "irregular")
        t = next(i for i, p in enumerate(e.prices) if p)
        cap = list(e.plan.capacity)
        cap[t] += 1
        with self.assertRaisesRegex(ValueError, "certify"):
            menu.optimum(e._replace(plan=e.plan._replace(capacity=tuple(cap))))
        path = [row[0] for row in e.plan.stages]
        path[0] = path[0]._replace(stock=0)
        with self.assertRaisesRegex(ValueError, "unrestricted"):
            menu.schedule(path, e.prices)


if __name__ == "__main__":
    unittest.main()
