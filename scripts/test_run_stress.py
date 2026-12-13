"""Check that reporting keeps distinct tasks and charges unsuccessful runs."""

import math
import unittest

from run_stress import accepted, shifted_mean


class StressScoreTest(unittest.TestCase):
    def test_integer_references_apply_only_to_integer_solves(self):
        row = {"mip_status": "opt", "mip_optimum": "4"}
        point = {
            "status": "Optimal",
            "objective": "3.2",
            "primal": "0",
            "dual": "0",
            "gap": "0",
            "violation": "0",
            "solve_s": "0.1",
        }
        self.assertTrue(accepted(point, row, "relax", 1e-6, 1))
        self.assertFalse(accepted(point, row, "milp", 1e-6, 1))
        point["objective"] = "4"
        self.assertTrue(accepted(point, row, "milp", 1e-6, 1))
        for change in [
            {"status": "NodeLimit"},
            {"gap": "0.1"},
            {"violation": "1e-7"},
            {"solve_s": "1.01"},
            {"objective": "nan"},
        ]:
            self.assertFalse(accepted(point | change, row, "milp", 1e-6, 1))

    def test_reference_infeasibility_and_missing_timing(self):
        row = {"mip_status": "inf"}
        result = {"status": "Infeasible", "solve_s": "0.1"}
        self.assertTrue(accepted(result, row, "milp", 1e-6, 1))
        self.assertFalse(accepted(result, row, "relax", 1e-6, 1))
        self.assertFalse(accepted({"status": "WallLimit"}, row, "milp", 1e-6, 1))
        self.assertAlmostEqual(shifted_mean([0.0, 1.0]), math.sqrt(2.0) - 1.0)
