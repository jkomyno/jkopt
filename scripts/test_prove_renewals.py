import unittest
from fractions import Fraction as Q
from random import Random

from check_renewals import generate, optimum
from prove_renewals import (
    Equipment,
    Model,
    advance,
    binary64,
    point,
    score,
    undominated,
)


def small_model():
    return Model(
        "equipment",
        {"cost": "N", "budget": "L", "uses": "E"},
        {
            "cost": {"A": "0.125", "B": "0.0625"},
            "budget": {"A": "0.1", "B": "0.2"},
            "uses": {"A": "1", "B": "1"},
        },
        {"budget": "0.3", "uses": "2"},
        {"A": [0, 2], "B": [0, 2]},
        "cost",
    )


def matches(left, right):
    def ages(stock):
        return [i for i, count in enumerate(stock) for _ in range(count)]

    for u, v in zip(left, right, strict=True):
        a, b = ages(u), ages(v)
        if len(a) < len(b) or any(a[i] > j for i, j in enumerate(b)):
            return False
    return True


def search(case, cutoff):
    initial = tuple((*c.initial, 0) for c in case.classes)
    states = {initial: 0}
    for t, period in enumerate(case.periods):
        classes = []
        for g, c in enumerate(case.classes):
            allowance = period.maximum if g else period.allowance
            classes.append(
                Equipment(
                    initial[g],
                    c.initial if t == 0 else (),
                    c.maintenance,
                    c.resale,
                    c.purchase,
                    c.fixed,
                    c.limit,
                    c.outputs(),
                    max(period.demand, period.minimum)
                    if allowance is None
                    else allowance,
                    period.rates[g],
                    period.maximum if g else period.minimum,
                )
            )
        states, _, _ = advance(
            classes, period.budget, period.demand, states, cutoff,
            tuple(not c.profile for c in case.classes),
        )
    return min(states.values(), default=None)


class RenewalProof(unittest.TestCase):
    def test_exact_input_precision_can_change_feasibility(self):
        solution = point(["A 1", "B 1"])
        self.assertEqual(score(small_model(), solution, Q), Q(3, 16))
        with self.assertRaisesRegex(ValueError, "budget"):
            score(small_model(), solution, binary64)

    def test_every_column_is_required_once(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            point(["A 1", "B 1", "A 1"])
        for wrong in (["A 1"], ["A 1", "B 1", "C 0"]):
            with self.assertRaisesRegex(ValueError, "variable sets"):
                score(small_model(), point(wrong), Q)

    def test_bad_point_cannot_establish_an_upper_bound(self):
        for line in ("A -1", "A 0.99999999999999999999", "A 3"):
            with self.assertRaisesRegex(ValueError, "bound violation"):
                score(small_model(), point([line, "B 1"]), Q)
        with self.assertRaisesRegex(ValueError, "uses"):
            score(small_model(), point(["A 1", "B 0"]), Q)

    def test_bit_intersections_match_explicit_age_pairing(self):
        rng = Random(19722)
        for _ in range(12):

            def group():
                return tuple(rng.randrange(3) for _ in range(3))

            states = {(group(), group()): rng.randrange(5) for _ in range(36)}
            expected = {
                x: cost
                for x, cost in states.items()
                if not any(
                    other != x and paid <= cost and matches(other, x)
                    for other, paid in states.items()
                )
            }
            self.assertEqual(undominated(states), expected)

    def test_age_sensitive_cap_preserves_an_older_inventory(self):
        young = ((0, 0), (1, 0))
        old = ((0, 0), (0, 1))
        states = {young: 0, old: 1}
        self.assertEqual(undominated(states), {young: 0})
        self.assertEqual(undominated(states, (True, False)), states)

    def test_every_false_cutoff_leaves_a_cheaper_schedule(self):
        for suite in ("small", "longer", "capped", "ageing"):
            for seed in range(971501, 971505):
                with self.subTest(suite=suite, seed=seed):
                    case = generate(seed, suite)
                    cost = int(64 * optimum(case))
                    self.assertIsNone(search(case, cost))
                    self.assertEqual(search(case, cost + 1), cost)


if __name__ == "__main__":
    unittest.main()
