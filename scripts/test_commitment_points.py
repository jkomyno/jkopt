"""Small exact controls for the unit-commitment feasibility replay."""

import unittest
from fractions import Fraction as Q

import cbf
from check_commitment_points import check, repair, verify


class Witness(unittest.TestCase):
    def setUp(self):
        # q = 1/3, a unit startup charge of 5 and a tight rotated cone.
        self.model = cbf.Cbf(
            "MIN", 4, 5, [("L+", 4)], [("QR", 3), ("L=", 1), ("L+", 1)],
            [(0, Q(3)), (1, Q(2)), (3, Q(1))], Q(1),
            [(0, 0, Q(1)), (1, 1, Q(1)), (2, 2, Q(1)), (3, 2, Q(3)),
             (4, 3, Q(1)), (4, 0, Q(-5))], [(3, Q(-1))],
        )
        self.x = [Q(1), Q(1, 18), Q(1, 3), Q(5)]

    def test_exact_repair(self):
        submitted = [Q(float(v)) for v in self.x]
        with self.assertRaises(ValueError):
            verify(self.model, [0], submitted)
        x = repair(self.model, [0], submitted)
        self.assertEqual(x, self.x)
        self.assertEqual(verify(self.model, [0], x), Q(82, 9))

    def test_no_rounding_in_acceptance(self):
        for j in range(len(self.x)):
            changed = self.x.copy()
            changed[j] -= Q(1, 10**80)
            with self.subTest(column=j), self.assertRaises(ValueError):
                verify(self.model, [0], changed)
        with self.assertRaises(ValueError):
            verify(self.model, [0], self.x[:-1])
        with self.assertRaises(ValueError):
            verify(self.model, [0], [Q(0), Q(0), Q(0), Q(0)])

    def test_reject_bad_signs_and_unknown_cones(self):
        for values, kind in (([1], "L-"), ([-1], "L+"), ([-1, -1, 0], "QR"), ([1], "?")):
            with self.subTest(kind=kind), self.assertRaises(ValueError):
                check(values, [(kind, len(values))])


if __name__ == "__main__":
    unittest.main()
