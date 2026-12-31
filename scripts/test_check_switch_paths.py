# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

import check_switch_paths as paths
from check_milp_forms import generated
from test_compare_known_milp import KnownOptimum


class SwitchPaths(KnownOptimum):
    def test_permuted_walks_match_independent_optima(self):
        for panel, suites in (
            ("switch-paths", paths.PATHS),
            ("branched-paths", paths.BRANCHED),
            ("mesh-paths", paths.MESH),
        ):
            examples = list(generated(347115, 1, panel))
            self.assertEqual(len(examples), len(suites))
            for (reference, _), suite in zip(examples, suites, strict=True):
                with self.subTest(suite=suite):
                    case = paths.generate(347115, suite)
                    self.assertTrue(all(u < v for u, v, *_ in case.edges))
                    self.assertEqual(reference["original"], paths.mps(case))
                    self.assert_highs_optimum(
                        paths.mps(case, 60139), reference["objective"]
                    )

    def test_parallel_rows_bind_independently(self):
        edges = [(0, 1, 1, -1.0, 2.0, -3.0), (0, 1, 0, -0.5, 1.0, 2.0)]
        case = paths.Case(2, [0.0, 1.0], edges, "parallel")
        self.assertEqual(paths.optimum(case), 2)
        self.assertEqual(paths.optimum(case._replace(caps=[0.5, 1.0])), 1)
        self.assertEqual(paths.optimum(case._replace(caps=[1.0, 1.0])), 0)


if __name__ == "__main__":
    unittest.main()
