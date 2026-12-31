# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_switch_covers as covers
from check_milp_forms import generated
from test_compare_known_milp import KnownOptimum


class SwitchCovers(KnownOptimum):
    def test_disjoint_and_aggregate_certificates_match_enumeration(self):
        for suite, groups, rows in (
            ("buckets", 2, [({0: 1, 1: 1}, 1), ({2: 3, 3: 3}, 3)]),
            ("rounded", 3, [({0: 1, 1: 1}, 1), ({1: 1, 2: 1}, 1), ({0: 1, 2: 1}, 1)]),
        ):
            case = covers.Case(
                4, rows + [({0: 5, 3: 1}, 3)], {1, 2, 3}, suite, {0, 2}, groups
            )
            expected = covers.optimum(case._replace(witness=None))
            self.assertEqual(covers.optimum(case), expected)
            self.assertEqual(expected, -1)
            with self.assertRaises(ValueError):
                covers.optimum(case._replace(witness={1, 2}))
            with self.assertRaises(ValueError):
                covers.optimum(case._replace(witness={0, 1, 2}))

    def test_shared_column_invalidates_disjoint_bound(self):
        case = covers.Case(
            3, [({0: 2, 1: 1}, 1), ({0: 2, 2: 1}, 1)], set(), "buckets", {1, 2}, 2
        )
        with self.assertRaises(ValueError):
            covers.optimum(case)

    def test_permuted_covers_match_independent_optima(self):
        for panel, suites in (
            ("covers", covers.SMALL),
            ("grouped-covers", covers.GROUPED),
            ("overlap-covers", covers.OVERLAP),
        ):
            examples = list(generated(537146, 1, panel))
            self.assertEqual(len(examples), len(suites))
            for (reference, _), suite in zip(examples, suites, strict=True):
                with self.subTest(suite=suite):
                    case = covers.generate(537146, suite)
                    self.assertEqual(reference["original"], covers.mps(case))
                    self.assert_highs_optimum(
                        covers.mps(case, 25291), reference["objective"]
                    )


if __name__ == "__main__":
    unittest.main()
