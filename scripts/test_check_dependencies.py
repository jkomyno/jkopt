import unittest
from itertools import product

from check_dependencies import SUITES, Case, Requirement, generate, least, mps, optimum


class Dependencies(unittest.TestCase):
    def test_weighted_chain_and_positive_cycle(self):
        a = Requirement(2, 2, ((1, 3), (0, 1)))
        b = Requirement(3, 1, ((1, 1), (2, 2)))
        c = Requirement(0, 1, ((2, 1), (3, 2)))
        self.assertEqual(least(4, [b, a]), [0, 0, 2, 5])
        self.assertIsNone(least(4, [a, b, c]))
        case = Case((1, 2, 3, 5), (0, 1, 2, 1), (1, 1, 2, 3), 2, (((a,),), ((b,), (c,))))
        self.assertEqual(optimum(case), 31)
        self.assertIn("z0_0 r0_0_0 -9", mps(case))
        with self.assertRaisesRegex(ValueError, "feasible"):
            optimum(case._replace(caps=(1, 2, 3, 4)))

    def test_small_cases_against_all_coordinates(self):
        for suite in SUITES:
            for seed in range(12):
                case = generate(seed, suite)
                self.assertEqual(case, generate(seed, suite))
                # Keep every inequality in up to three groups, with at most
                # four quantities. Choose a small uniform box.
                group = case.groups[0]
                ids = sorted({j for arm in group for r in arm
                              for j in [r.target, *(u for u, _ in r.inputs)]})
                groups = tuple(g for g in case.groups if all(
                    r.target in ids and all(i in ids for i, _ in r.inputs)
                    for arm in g for r in arm
                ))[:3]
                caps = tuple(5 if i in ids else 0 for i in range(len(case.caps)))
                small = case._replace(caps=caps, groups=groups)
                prices = []
                for x in product(*(range(v + 1) for v in caps)):
                    if all(any(all(
                        x[r.target] >= r.extra + sum(a * x[i] for i, a in r.inputs)
                        for r in arm
                    ) for arm in g) for g in groups):
                        peak = max(v + b for v, b in zip(x, case.tails, strict=True))
                        prices.append(peak * case.peak + sum(
                            v * c for v, c in zip(x, case.prices, strict=True)
                        ))
                if prices:
                    self.assertEqual(optimum(small), min(prices))
                else:
                    with self.assertRaises(ValueError):
                        optimum(small)

    def test_unknown_family(self):
        with self.assertRaisesRegex(ValueError, "dependency"):
            generate(1, "unknown")
