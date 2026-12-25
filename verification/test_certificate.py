"""Negative controls must be rejected by the real proof path, including the audit."""

import unittest
from fractions import Fraction
from unittest.mock import patch

from arithmetic import row_proof
from certificate import (
    HERE,
    Leaf,
    Problem,
    Split,
    Witness,
    Word,
    check,
    emit_nearby,
    emit_row_error,
    verify,
)
from rays import infeasible, unbounded
from recover import reconstruct, recover
from replay import game_proof, qp_ray, socp_ray

LP = Problem((1,), (((-1,), -1),))
GOOD = Witness((1,), 1, 0, ((0, 1),))


class Recovery(unittest.TestCase):
    def test_local_row_error_cannot_hide_behind_a_correct_sum(self):
        # 1 + 1 still reports 2. Alter only the first stored coefficient,
        # isolated product or prefix. Each zero local budget must fail.
        one, two = Word.double(1), Word.double(2)
        for index in (2, 4, 5):
            first = [one] * 6
            first[index] = two
            proof = row_proof([first, [one] * 5 + [two]], 2, None)
            with (
                self.subTest(index=index),
                self.assertRaisesRegex(RuntimeError, "error:"),
            ):
                check("import Jkopt\nopen Jkopt\n" + proof, ["result", "values"])

    def test_original_point_and_offset(self):
        # Minimum 1/2 at x = 1/3. Preserve the actual rounded binary64 answer.
        p = Problem((-3,), (), ((0, 0, Fraction(9, 2)),), offset=1)
        point = (Word.double(1 / 3),)
        witness = recover(p, point, Fraction(1, 10**30))
        self.assertEqual(witness.lower, Fraction(1, 2))
        self.assertEqual(witness.point, point)
        verify(p, witness, Word.double(0.5))
        with self.assertRaisesRegex(ValueError, "gap"):
            recover(p, point)

    def test_nearby_is_distinct_from_feasibility(self):
        # The objective is exact even if the second coordinate violates y >= 1.
        p = Problem((1, 0), (((-1, 0), -1), ((0, -1), -1)))
        point = (1, Word("f64", 0x3FEFFFFFFFFFFFFF))
        with self.assertRaisesRegex(ValueError, "infeasible"):
            recover(p, point)
        w = reconstruct(p, point)
        self.assertEqual(w.point, (1, 1))
        for tolerance, report in [(0, 1), (Fraction(1, 10**12), 2)]:
            code = emit_nearby(p, w, point, report, tolerance)
            with self.assertRaisesRegex(RuntimeError, "error:"):
                check("import Jkopt\nopen Jkopt\n" + code, ["result", "nearby"])

    def test_rounded_residual_rejects_wrong_maximum_and_scale(self):
        p = Problem((1,), (((-1,), -1),))
        observed = (Word("f64", 0x3FEFFFFFFFFFFFFF),)
        code = emit_nearby(p, GOOD, observed, 1, Fraction(1, 10**12))
        unit = Fraction(1, 2**53)
        for maximum, tolerance in [(0, unit), (2 * unit, unit), (unit, 0)]:
            proof = code + emit_row_error(p, maximum, tolerance)
            with self.assertRaisesRegex(RuntimeError, "error:"):
                check(
                    "import Jkopt\nopen Jkopt\n" + proof,
                    ["result", "nearby", "rowError"],
                )

    def test_irrational_cone_norm(self):
        # min t with (t, 1, 1) in the cone. The nearest binary64 sqrt(2)
        # is feasible. Its predecessor is just outside.
        p = Problem((1,), (), cones=((((1,), 0), ((0,), 1), ((0,), 1)),))
        point = (Word("f64", 0x3FF6A09E667F3BCD),)
        w = recover(p, point, Fraction(1, 10**15))
        self.assertLess(w.lower**2, 2)
        verify(p, w, point[0])
        with self.assertRaisesRegex(ValueError, "infeasible cone"):
            recover(p, (Word("f64", point[0].bits - 1),))
        with self.assertRaisesRegex(ValueError, "gap"):
            recover(p, point)

    def test_two_cone_supports_and_priced_row(self):
        # min t+u+z subject to (t,z) and (u,2z) in the cone, z >= 1.
        p = Problem(
            (1, 1, 1),
            (((0, 0, -1), -1),),
            cones=(
                (((1, 0, 0), 0), ((0, 0, 1), 0)),
                (((0, 1, 0), 0), ((0, 0, 2), 0)),
            ),
        )
        w = recover(p, (1, 2, 1))
        self.assertEqual(w.prices, ((0, 4),))
        verify(p, w, 4)

    def test_negative_split_and_shared_budget(self):
        p = Problem((-1,), (((1,), Fraction(-1, 2)),), integers=(0,))
        with self.assertRaisesRegex(ValueError, "budget exhausted"):
            recover(p, (-1,), budget=3)
        w = recover(p, (-1,))
        self.assertEqual(w.tree.k, -1)
        self.assertTrue(w.tree.right.contradiction)
        verify(p, w)
        with self.assertRaisesRegex(ValueError, "cheaper"):
            recover(p, (-2,))
        with self.assertRaisesRegex(ValueError, "fractional"):
            recover(p, (Fraction(-1, 2),))

    def test_unsupported_or_false_claim(self):
        for p, point, reason in [
            (Problem((0, 0), (), ((0, 1, 1),)), (0, 0), "indefinite"),
            (Problem((-1,), ()), (0,), "supporting prices"),
            (LP, (0,), "infeasible"),
            (Problem((0,) * 9, ()), (0,) * 9, "dimensions"),
            (
                Problem((0,), (), cones=((((1,), 0), ((0,), 1)),), integers=(0,)),
                (1,),
                "integer",
            ),
        ]:
            with (
                self.subTest(reason=reason),
                self.assertRaisesRegex(ValueError, reason),
            ):
                recover(p, point)


class Controls(unittest.TestCase):
    def test_incorrect_game_witness(self):
        for index in (0, 4, 7, 9):
            words = ["1", "0", "0", "1"] + ["0.5"] * 6
            words[index] = "0.49999999999999994"
            with (
                self.subTest(index=index),
                self.assertRaisesRegex(RuntimeError, "error:"),
            ):
                check("import Jkopt\n" + game_proof(words), ["result"])

    def test_invalid_flight_and_tag_claims(self):
        source = (HERE / "Games.lean").read_text()
        for claim in (
            "example : (1:ℝ) + 1^2/10 < 11/10 := by norm_num",
            "example : tagScore false [(true, true)] = 1 := by decide",
            "example : tagScore true [(false, true), (false, true)] = 2 := by decide",
            "example : (0:ℝ) ≤ (1-1/2)^2 + 2*(1/2)*(-2) + (1/2)^2 := by norm_num",
        ):
            with (
                self.subTest(claim=claim),
                self.assertRaisesRegex(RuntimeError, "error:"),
            ):
                check(source + "\n" + claim, ["flightMinimax"])

    def test_hji_grid_margins(self):
        source = (HERE / "Games.lean").read_text()

        def verify_grid(proxy, cell):
            proof = f"""
theorem gridWitness : 0 < (1/20 - {cell} : ℝ) := by
  have response := hjiResponseBound (n := 1) (Response := Unit)
    (fun _ => 1/10) (fun _ => 1) (fun _ => 1/20) (fun _ => 1)
    (1/10) ({proxy}) (by intro i; norm_num [min_def])
    (by intro u; exact ⟨0, by norm_num, by norm_num⟩) ()
  have bound : 1/10 - ({proxy} : ℝ) ≤ 1/20 :=
    response.trans (min_le_left _ _)
  apply hjiGridEscape (n := 1) (fun _ => 1/10 - {proxy}) (fun _ => 2)
    ({cell}) 1 3 2 _
  · intro i
    norm_num
  · exact Or.inl ⟨0, le_rfl, sub_le_sub bound le_rfl⟩
  · norm_num
"""
            check(source + proof, ["hjiResponseBound", "hjiGridEscape", "gridWitness"])

        verify_grid("1/20", "1/40")
        # A missing proxy error and an exact zero at the cell edge both invalidate escape.
        for proxy, cell in [("0", "1/40"), ("1/20", "1/20")]:
            with (
                self.subTest(proxy=proxy, cell=cell),
                self.assertRaisesRegex(RuntimeError, "unsolved goals"),
            ):
                verify_grid(proxy, cell)

    def test_feasibility(self):
        # The objective alone looks better than optimal.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(LP, Witness((0,), 1, 0, GOOD.prices))

    def test_farkas_price_sign(self):
        # Both constraints are feasible. The wrong sign would make a
        # negative weighted sum possible even at x = 0.
        p = Problem((0,), (((1,), 1), ((2,), 0)))
        code = infeasible(p, (2, -1))
        with self.assertRaisesRegex(RuntimeError, "error:"):
            check("import Jkopt\nopen Jkopt\n" + code, ["result"])

    def test_unbounded_requires_a_feasible_improving_ray(self):
        p = Problem((-2, 1), (((1, -1), -1), ((-1, 0), 0), ((0, -1), 0)))
        for base, direction in [
            ((0, 0), (1, 1)),  # infeasible start
            ((0, 1), (1, 0)),  # exits first row
            ((0, 1), (1, 2)),  # feasible but cost is constant
        ]:
            with self.subTest(base=base, direction=direction):
                code = unbounded(p, base, direction)
                with self.assertRaisesRegex(RuntimeError, "error:"):
                    check("import Jkopt\nopen Jkopt\n" + code, ["result"])

    def test_coupled_qp_ray(self):
        def replay(cross, step):
            data = [-1, -1, 1, -1, 0, 1, cross, cross, 1, 0, 0, 1, step]
            line = "QpUnbounded " + " ".join(
                f"{Word.double(v).bits:016x}" for v in data
            )
            check("import Jkopt\nopen Jkopt\n" + qp_ray(line), ["result"])

        replay(-1, 1)
        # A nonzero quadratic term breaks the slope identity even on the equality.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            replay(0, 1)
        with self.assertRaisesRegex(RuntimeError, "error:"):
            replay(-1, 1 + 2**-52)

    def test_opposing_cone_ray(self):
        def replay(head, tail):
            data = [0, 1, 1, -2, 0, 1, 1, 2, head, 1, 1, tail]
            line = "SocpInfeasible " + " ".join(
                f"{Word.double(v).bits:016x}" for v in data
            )
            check("import Jkopt\nopen Jkopt\n" + socp_ray(line), ["result"])

        replay(1, -1)
        # The first mutation leaves the dual cone. The second keeps both
        # duals feasible but leaves a nonzero coefficient on the free column.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            replay(1 - 2**-53, -1)
        with self.assertRaisesRegex(RuntimeError, "error:"):
            replay(1, -1 + 2**-53)
        # A zero sum gives no contradiction, even with exact cancellation.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            replay(3, -1)

    def test_wrong_sign(self):
        # The polynomial identity holds but -x is unbounded below here.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(Problem((-1,), LP.rows), Witness((1,), -1, 0, ((0, -1),)))

    def test_gap(self):
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(LP, Witness((2,), 1, Fraction(1, 2), GOOD.prices))

    def test_missing_cross_term(self):
        # The supplied square expands to x²+2xy+y². The model omits 2xy.
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(
                Problem((0, 0), (), ((0, 0, 1), (1, 1, 1))),
                Witness((0, 0), 0, 0, (), ((1, (1, 1), 0),)),
            )

    def test_cone_outside_by_one_ulp(self):
        block = (((1,), 0), ((0,), 3), ((0,), 4))
        p = Problem((1,), (), cones=(block,))
        dual = (1, Fraction(-3, 5), Fraction(-4, 5))
        w = Witness((Word("f64", 0x4013FFFFFFFFFFFF),), 5, 0, dual_cones=(dual,))
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(p, w)

    def test_cone_negative_dual_head(self):
        # The squared norm and polynomial identity both pass for -1.
        cones = ((((1,), 0), ((0,), 0)),)
        verify(
            Problem((1,), (), cones=cones), Witness((0,), 0, 0, dual_cones=((1, 0),))
        )
        w = Witness((0,), 0, 0, dual_cones=((-1, 0),))
        with self.assertRaisesRegex(RuntimeError, "unsolved goals"):
            verify(Problem((-1,), (), cones=cones), w)

    def test_exhaustive_integer_split(self):
        # min -x for integer x ≤ -1/2. Only the left child is feasible.
        p = Problem((-1,), (((1,), Fraction(-1, 2)),), integers=(0,))
        left = Leaf(((1, 1),))
        right = Leaf(((0, 2), (1, 2)), contradiction=True)
        tree = Split(0, -1, left, right)
        verify(p, Witness((-1,), 1, 0, tree=tree))
        with self.assertRaisesRegex(TypeError, "missing proof child"):
            verify(p, Witness((-1,), 1, 0, tree=Split(0, -1, left, None)))
        # Move the split so the supposedly empty child now contains -1.
        with self.assertRaisesRegex(RuntimeError, "ring"):
            verify(p, Witness((-1,), 1, 0, tree=Split(0, -2, left, right)))

    def test_continuous_split_and_fractional_incumbent(self):
        p = Problem((0, 0), (), integers=(0,))
        with self.assertRaisesRegex(ValueError, "integer column"):
            verify(p, Witness((0, 0), 0, 0, tree=Split(1, 0, Leaf(()), Leaf(()))))
        with self.assertRaisesRegex(RuntimeError, "unsolved goals"):
            verify(p, Witness((Fraction(1, 2), 0), 0, 0, tree=Leaf(())))

    def test_forged_objective(self):
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(LP, GOOD, 0)

    def test_report_cannot_spend_the_gap_twice(self):
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(LP, Witness((2,), 1, 1, GOOD.prices), 3)

    def test_mutated_decoder(self):
        # Scratch mutation of the actual emitter. Preserve the word for 2.0
        # but lie about its rational value. The LP would accept 1.0.
        with (
            patch("certificate.struct.unpack", return_value=(1.0,)),
            self.assertRaisesRegex(RuntimeError, "decide"),
        ):
            verify(LP, Witness((Word.double(2),), 1, 0, GOOD.prices))

    def test_same_payload_different_format(self):
        # 0x3c00 encodes one in binary16 and 1/128 in bfloat16.
        verify(LP, Witness((Word("f16", 0x3C00),), 1, 0, GOOD.prices))
        with self.assertRaisesRegex(RuntimeError, "error:"):
            verify(LP, Witness((Word("bf16", 0x3C00),), 1, 0, GOOD.prices))

    def test_untrusted_axiom(self):
        with self.assertRaisesRegex(ValueError, "untrusted axiom"):
            check(
                "import Jkopt\naxiom bogus : False\ntheorem fake : False := bogus\n",
                ["fake"],
            )

    def test_malformed(self):
        for word in (
            Word("f16", 65536),
            Word("f32", 0x7F800000),
            Word.double(float("nan")),
        ):
            with self.assertRaises((OverflowError, ValueError)):
                verify(LP, Witness((word,), 1, 0, GOOD.prices))
        with self.assertRaises(ValueError):
            verify(LP, Witness((1,), 1, 0, ((-1, 1),)))


if __name__ == "__main__":
    unittest.main()
