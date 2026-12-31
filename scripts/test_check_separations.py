import unittest
from itertools import product

from check_separations import SUITES, Case, generate, mps, optimum


class Separations(unittest.TestCase):
    def test_two_jobs_against_all_coordinates(self):
        for suite in SUITES:
            for seed in range(10):
                case = generate(seed, suite)
                n = len(case.tails)
                # Select just the first pair and renumber its vertical axis.
                group = tuple(
                    tuple((a % n + 2 * (a // n), b % n + 2 * (b // n), d) for a, b, d in rule)
                    for rule in case.groups[0]
                )
                small = Case(
                    case.tails[:2], case.heights[:2], case.prices[:2] + case.prices[n:n + 2],
                    case.peak, (group,), case.scale,
                )
                self.assertEqual(optimum(small), exhaustive(small), (suite, seed))

    def test_zero_cycle_and_inconsistent_positive_cycle(self):
        equal = ((0, 1, 0), (1, 0, 0))
        cycle = ((0, 1, 1), (1, 0, 0))
        pair = Case((1, 2), (), (2, 1), 5, ((cycle, equal),), 1)
        self.assertEqual(optimum(pair), 10)
        with self.assertRaisesRegex(ValueError, "feasible"):
            optimum(pair._replace(groups=((cycle,),)))

    def test_fractional_delay_sets_a_strictly_fractional_optimum(self):
        case = Case((2, 1), (), (3, 5), 10, ((((0, 1, 1),), ((1, 0, 1),)),), 2)
        self.assertEqual(optimum(case), 22.5)
        model = mps(case)
        self.assertIn("x1 edge0_0_0 2", model)
        self.assertIn("BV bnd rule0_0", model)
        self.assertIn("rhs pick0 1", model)

    def test_priority_can_change_the_best_order(self):
        cases = [generate(seed, "priority") for seed in range(50)]
        self.assertTrue(any(c.peak == max(c.prices) for c in cases))
        self.assertTrue(any(c.peak < max(c.prices) for c in cases))
        # Paying to delay the expensive job gives an earlier finish.
        c = Case((1, 4), (), (9, 1), 1, ((((0, 1, 2),), ((1, 0, 1),)),), 1)
        self.assertEqual(optimum(c), 8)
        self.assertEqual(optimum(c._replace(peak=10)), 49)

    def test_reject_unknown_suite(self):
        with self.assertRaisesRegex(ValueError, "separation"):
            generate(1, "other")


def exhaustive(case):
    extent = max(d for rule in case.groups[0] for _, _, d in rule)
    heights = [range(case.scale * h + 1) for h in case.heights]
    values = []
    for x in product(range(extent + 1), range(extent + 1), *heights):
        if not any(all(x[b] - x[a] >= d for a, b, d in rule) for rule in case.groups[0]):
            continue
        peak = max(x[i] + case.scale * d for i, d in enumerate(case.tails))
        values.append(case.peak * peak + sum(c * y for c, y in zip(case.prices, x, strict=True)))
    return min(values) / case.scale
