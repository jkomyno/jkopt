"""Controls for the integer lower bound and feasible schedule witnesses."""

import unittest
from itertools import product
from random import Random

import check_schedule_sample as schedules
from check_milp_forms import inputs


class RectangleSchedules(unittest.TestCase):
    def setUp(self):
        self.example = dict(
            seed="1", width="6", height="2", jobs=" ".join(["3,2,1,1"] * 4),
            delay="2", assignment="0011", prices="0 0 0 0",
        )

    def test_strict_improvement_requires_a_disjoint_cover(self):
        self.assertGreater(schedules.verify(self.example), 0)
        # Tight rebates rule out an improvement without listing any cells.
        priced = dict(self.example, prices="100000 100000 100000 100000")
        self.assertEqual(schedules.verify(priced), 0)
        for record in (self.example, priced):
            with self.assertRaisesRegex(ValueError, "cheaper partition"):
                schedules.verify(dict(record, assignment="0001", delay="3"))

    def test_reject_invalid_geometry_rebates_and_witnesses(self):
        for field, value, error in (
            ("width", "2", "dimensions"),
            ("height", "0", "dimensions"),
            ("jobs", "1,2,1,1 " + "3,2,1,1 " * 3, "common cells"),
            ("prices", "0 0 0", "price range"),
            ("prices", f"0 {2**62} 0 {-2**62}", "price range"),
            ("assignment", "0102", "assignment"),
            ("assignment", "001", "assignment"),
            ("delay", "1", "assignment cost"),
        ):
            with self.subTest(field=field, value=value), self.assertRaisesRegex(ValueError, error):
                schedules.verify(dict(self.example, **{field: value}))

    def test_compare_to_every_small_assignment(self):
        # Compute waiting times directly in each cell, including empty cells.
        rng = Random(2519704)
        for q in range(1, 5):
            for _ in range(6):
                jobs = sorted(
                    [(rng.randint(1, 8), rng.randint(1, 9)) for _ in range(6)],
                    key=lambda j: j[0] / j[1],
                )

                def cost(pattern):
                    loads = [0] * q
                    waiting = 0
                    for k, (duration, weight) in zip(pattern, jobs, strict=True):
                        waiting += loads[k] * weight
                        loads[k] += duration
                    return waiting

                low = min(product(range(q), repeat=len(jobs)), key=cost)
                record = dict(
                    self.example, width=str(q), jobs=" ".join(f"1,2,{d},{w}" for d, w in jobs),
                    assignment="".join(map(str, low)), delay=str(cost(low)),
                    prices=" ".join(str(rng.randint(-200000, 9000000)) for _ in jobs),
                )
                schedules.verify(record)
                case = schedules.model(record)
                self.assertEqual(schedules.optimum(case), case.base + cost(low))
                if q > 1:
                    serial = (0,) * len(jobs)
                    with self.assertRaisesRegex(ValueError, "cheaper partition"):
                        schedules.verify(dict(record, assignment="0" * len(jobs), delay=cost(serial)))

    def test_subset_cost_is_independent_of_job_order(self):
        for suite in schedules.GRIDS:
            case = schedules.generate(328631, suite)
            reverse = case._replace(jobs=case.jobs[::-1], gaps=case.gaps[::-1])
            self.assertEqual(schedules.optimum(reverse), schedules.optimum(case))

    def test_frozen_inputs(self):
        totals = [
            (312, 475712786888), (672, 2804263410459), (432, 5991264795224),
            (512, 7453582906384), (256, 1497252916396),
        ]
        for panel, expected in zip(schedules.PANELS, totals, strict=True):
            rows = [r for r, _ in inputs(panel)]
            self.assertEqual((len(rows), sum(int(r["objective"]) for r in rows)), expected)
            for record in rows[::81]:
                schedules.verify(record)
                schedules.instance(record)
            with self.assertRaisesRegex(ValueError, "changed schedule input"):
                schedules.instance(dict(rows[0], sha256=""))


if __name__ == "__main__":
    unittest.main()
