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

    def test_linked_degrees_and_lower_bounds(self):
        for suite in covers.LINKED:
            sizes = set()
            for seed in range(144028, 144060):
                case = covers.generate(seed, suite)
                load = [0] * case.n
                for row, demand in case.rows[:case.groups]:
                    sizes.add(len(row))
                    self.assertGreater(demand, 0)
                    for j, weight in row.items():
                        load[j] += weight
                self.assertEqual(len(set(load)), 1)
                self.assertGreaterEqual(load[0], 2)
                self.assertEqual(covers.minimum(case), len(case.witness))
            self.assertGreater(len(sizes), 1)

    def test_permuted_covers_match_independent_optima(self):
        for panel, suites in (
            ("covers", covers.SMALL),
            ("grouped-covers", covers.GROUPED),
            ("overlap-covers", covers.OVERLAP),
            ("linked-covers", covers.LINKED),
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
