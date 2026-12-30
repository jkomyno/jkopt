# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import csv
import unittest
from pathlib import Path

from check_lot_flows import PRICE_SUITES, Plan, generate, mps, optimum
from generate_lots import STORAGE, Period, periods
from generate_lots import optimum as lot_cost
from test_compare_known_milp import KnownOptimum
from test_report_milp_forms import check_saved
from test_report_milp_heap import paired_results


class LotTest(KnownOptimum):
    def test_existing_lot_panel(self):
        for n in (4, 8, 16, 32, 64, 128):
            stages = periods(n)
            plan = Plan(tuple(stages), (STORAGE,) * n, False, False, False)
            self.assertEqual(optimum(plan), lot_cost(stages))

    def test_carry_meets_later_demand_at_one_setup(self):
        stages = (Period(0, 8, 23, 3, 2), Period(6, 0, 9, 0, 1))
        plan = Plan(stages, (6, 0), True, True, False)
        self.assertEqual(optimum(plan), 23 + 6 * (3 + 2))
        with self.assertRaisesRegex(ValueError, "no feasible"):
            optimum(plan._replace(storage=(5, 0)))

    def test_order_changes_do_not_change_rows(self):
        for suite in ("wide", "cumulative", "combined"):
            case = generate(619201, suite)
            lines = [mps(case, k) for k in (None, "reverse", 942311)]
            self.assertEqual(len(set(lines)), 3)
            for text in lines:
                self.assertEqual(
                    sorted(text.splitlines()), sorted(lines[0].splitlines())
                )

    def test_price_changes_and_forced_stock_match_highs(self):
        for suite in PRICE_SUITES:
            for seed in range(938412, 938416):
                with self.subTest(suite=suite, seed=seed):
                    case = generate(seed, suite)
                    if suite == "bottlenecks":
                        self.assertTrue(
                            any(p.capacity < p.demand for p in case.periods)
                        )
                    self.assert_highs_optimum(mps(case), optimum(case), places=5)

    def test_combinations_match_highs(self):
        for i, order in enumerate((None, "reverse", 942311)):
            for suite in ("narrow", "wide", "cumulative", "combined"):
                with self.subTest(suite=suite, order=order):
                    case = generate(619200 + i, suite)
                    self.assert_highs_optimum(mps(case, order), optimum(case), places=6)


class SavedInventory(unittest.TestCase):
    def test_inventory_runs(self):
        tables = (
            Path(__file__).resolve().parents[1] / "benchmarks/results/milp/inventory"
        )
        # Supplied and audited passes for the new build, then the baseline.
        scores = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (48, 52, 48, 52),
            "compact-mixed": (41, 43, 40, 42),
            "rewrite-ordered": (3, 3, 3, 3),
            "rewrite-signed": (3, 3, 0, 0),
            "rewrite-redundant": (3, 3, 0, 0),
            "rewrite-split": (3, 3, 0, 0),
            "rewrite-odd": (3, 3, 0, 0),
            "rewrite-slack": (3, 3, 3, 3),
            "rewrite-mixed": (3, 3, 0, 0),
            "rewrite-objective": (3, 3, 3, 3),
            "rewrite-mixed-objective": (3, 3, 0, 0),
            "rewrite-complement": (3, 3, 0, 0),
            "rewrite-mixed-complement": (3, 3, 0, 0),
            "rewrite-shifted": (3, 3, 3, 3),
            "rewrite-mixed-shifted": (3, 3, 0, 0),
            "public": (6, 6, 6, 6),
            "different": (2, 2, 0, 0),
            "inventory-ordered": (256, 256, 256, 256),
            "inventory-signed": (256, 256, 107, 107),
            "inventory-mixed-shifted": (256, 256, 109, 109),
            "stock-prices-ordered": (256, 256, 214, 214),
            "stock-prices-signed": (256, 256, 62, 62),
            "stock-prices-mixed-shifted": (256, 256, 64, 64),
            "pricing-public": (15, 15, 15, 15),
            "pricing-inventory": (288, 288, 288, 288),
            "pricing-tariffs": (288, 288, 288, 288),
            "repeat-aligninq": (0, 0, 0, 0),
            "repeat-gmu-35-40": (0, 0, 0, 0),
            "repeat-gmu-35-50": (0, 0, 0, 0),
            "repeat-mas74": (0, 0, 0, 0),
            "repeat-mas76": (0, 0, 0, 0),
            "repeat-neos17": (0, 0, 0, 0),
            "repeat-gen-ip002": (0, 0, 0, 0),
            "repeat-gen-ip054": (0, 0, 0, 0),
            "repeat-neos-1396125": (0, 0, 0, 0),
            "repeat-mixed-assign1-5-8": (0, 0, 0, 0),
            "repeat-mixed-gen-ip002": (0, 0, 0, 0),
            "repeat-mixed-gmu-35-40": (0, 0, 0, 0),
            "repeat-mixed-mas74": (0, 0, 0, 0),
            "repeat-mixed-mas76": (0, 0, 0, 0),
        }
        heap = {
            "heap-different": 1,
            "heap-public": 3,
            "heap-rewrite": 3,
            "heap-inventory": 96,
            "heap-inventory-fresh": 128,
            "heap-inventory-mixed": 128,
            "heap-stock-prices": 96,
            "heap-stock-prices-fresh": 128,
            "heap-stock-prices-mixed": 128,
            "heap-sample": 24,
            "heap-compact": 72,
        }
        with (tables / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                name = run["table"]
                if run["tool"] == "jkopt":
                    check_saved(
                        self, f"inventory/{name}", run["options"], scores.pop(name)
                    )
                    if name == "fixed" or name.startswith("repeat-"):
                        with (tables / f"{name}.tsv").open() as records:
                            rows = csv.DictReader(records, delimiter="\t")
                            for a, b in zip(rows, rows, strict=True):
                                for key in ("objective", "bound", "residual", "nodes"):
                                    self.assertEqual(
                                        a[key], b[key], (name, a["name"], key)
                                    )
                                if a["name"] != "neos-1396125":
                                    self.assertEqual(a["iterations"], b["iterations"])
                    continue
                self.assertEqual(run["tool"], "jkopt-heap")
                table = tables / f"{name}.tsv"
                for _, case, a, b in paired_results(
                    self, table, run["options"], heap.pop(name)
                ):
                    with self.subTest(table=name, model=case["name"]):
                        if name == "heap-rewrite":
                            self.assertEqual(a["status"], "NodeLimit")
                            self.assertEqual(b["status"], "Optimal")
                            self.assertEqual(b["objective"], "45592")
                            self.assertEqual(b["bound"], "45592")
                            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))
                        else:
                            for key in (
                                "objective",
                                "bound",
                                "status",
                                "nodes",
                                "iterations",
                            ):
                                self.assertEqual(a[key], b[key], key)
                            if a["violation"] != b["violation"]:
                                self.assertEqual(
                                    case["name"], "lot_flows-steady-306574"
                                )
                                self.assertEqual(
                                    (float(a["violation"]), float(b["violation"])),
                                    (1.7053025658242404e-13, 1.4210854715202004e-14),
                                )
                        for key in ("allocations", "total_bytes", "peak_live_bytes"):
                            self.assertLessEqual(int(b[key]), int(a[key]), key)
        self.assertFalse(scores)
        self.assertFalse(heap)


if __name__ == "__main__":
    unittest.main()
