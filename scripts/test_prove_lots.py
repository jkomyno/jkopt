"""Independent controls for the uncapacitated lot certificate."""

import unittest
from itertools import product

from prove_lots import SETUP, Model, intervals, periods, prove, score


def example():
    rows = {
        "OBJ": {"C0(1)": 1},
        "c0": {"C1(2)": -1, "a": SETUP, "b": SETUP},
        "c111": {"C798(2)": -1, "u": 1, "v": 1},
        "c222": {"C0(1)": -1, "C1(2)": 1, "C798(2)": 1},
        "xa": {"x": 1, "a": -3},
        "yb": {"y": 1, "b": -2},
        "last": {"y": 1, "x": 1, "v": -1},
        "first": {"x": 1, "u": -1},
        "bound": {"u": 1},
    }
    sense = {**dict.fromkeys(rows, "E"), "OBJ": "N", "xa": "L", "yb": "L", "bound": "G"}
    point = {
        "C0(1)": SETUP + 2,
        "C1(2)": SETUP,
        "C798(2)": 2,
        "a": 1,
        "b": 0,
        "x": 3,
        "y": 0,
        "u": 2,
        "v": 0,
    }
    model = Model(
        sense,
        rows,
        {"first": 1, "last": 3},
        {"a", "b"},
        {"a": 1, "b": 1, "x": 3, "y": 2},
        set(point),
    )
    return model, point


class Certificate(unittest.TestCase):
    def test_all_opening_patterns_include_zero_demand_and_ties(self):
        for demand in product(range(3), repeat=5):
            for setup in (0, 1, 7):
                answers = []
                for enabled in product([False, True], repeat=len(demand)):
                    last = None
                    cost = setup * sum(enabled)
                    for i, (active, d) in enumerate(zip(enabled, demand, strict=True)):
                        if active:
                            last = i
                        if d and last is None:
                            break
                        if d:
                            cost += d * (i - last)
                    else:
                        answers.append(cost)
                self.assertEqual(intervals(demand, setup)[0][-1], min(answers))

    def test_plan_attains_lower_bound(self):
        m, point = example()
        rows = list(prove(m, point))
        self.assertEqual([r[:4] for r in rows], [(1, 1, 1, 400), (2, 2, 1, 402)])

    def test_extra_setup_is_feasible_and_suboptimal(self):
        m, point = example()
        point["b"] = 1
        point["C1(2)"] += SETUP
        point["C0(1)"] += SETUP
        self.assertEqual(score(m, point), 802)
        with self.assertRaisesRegex(ValueError, "lower bound"):
            list(prove(m, point))

    def test_checks_remaining_rows_and_limits(self):
        m, point = example()
        m.rhs["bound"] = 3
        with self.assertRaisesRegex(ValueError, "row violation"):
            list(prove(m, point))
        m.upper["x"] = 2
        with self.assertRaisesRegex(ValueError, "invalid bound"):
            list(prove(m, point))

    def test_requires_the_price_and_gate_structure(self):
        for row, col in (("xa", "a"), ("first", "x"), ("c111", "u"), ("c0", "a")):
            m, _ = example()
            m.rows[row][col] = 2
            with self.assertRaises(ValueError):
                periods(m)


if __name__ == "__main__":
    unittest.main()
