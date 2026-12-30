"""Positive and negative controls for exact transportation pricing."""

import csv
import tempfile
import unittest
from itertools import product
from pathlib import Path
from unittest.mock import patch

import check_transport as small
import check_transport_scale as large
import prove_transport as proof


class TransportPlans(unittest.TestCase):
    def test_integer_price_tables_match_direct_enumeration(self):
        for suite in (*small.SUITES, *small.EXTENDED):
            for seed in range(918500, 918504):
                case = small.generate(seed, suite)
                value = int(small.optimum(case))
                with self.subTest(suite=suite, seed=seed):
                    self.assertEqual(proof.optimum(case, value), value)
                    self.assertIsNone(proof.optimum(case, value - 1))

    def test_prices_are_suggestions_and_all_allocations_are_retained(self):
        for seed in range(16):
            prices = {
                (i, j): ((seed + i + j) % 3, (seed * i + 2 * j) % 5 - 3)
                for i, j in product(range(2), repeat=2)
            }
            case = small.Case((3, 4), (5, 2), prices, False)
            candidates = []
            for x in range(1, 4):
                shipment = (x, 3 - x, 5 - x, x - 1)
                cost = sum(
                    c + r * q
                    for q, (c, r) in zip(shipment, prices.values(), strict=True)
                    if q
                )
                candidates.append((cost, shipment))

            def arbitrary(margin, data, scale, rounds):
                return {
                    e: [(k**2 - 4) * (-1) ** k for k in range(len(p))]
                    for e, p in data.items()
                }

            with patch.object(proof, "hints", arbitrary):
                for limit in [
                    min(c for c, _ in candidates) - 1,
                    *[c for c, _ in candidates],
                ]:
                    found = sorted(
                        (c, tuple(plan.values()))
                        for c, plan in proof.plans(case, limit)
                    )
                    self.assertEqual(
                        found, sorted(p for p in candidates if p[0] <= limit)
                    )

    def test_invalid_claims_and_missing_lanes(self):
        case = small.generate(23, "setup")
        fees = dict(case.prices)
        fees[0, 0] = (-1, 4)
        for invalid in (
            case._replace(prices=fees),
            case._replace(flow_unit=2),
            case._replace(supply=(1,)),
            case._replace(prices={}),
        ):
            with self.assertRaises(ValueError):
                list(proof.plans(invalid, 90))
        with self.assertRaises(ValueError):
            proof.optimum(case, 0.5)
        with (
            patch.object(proof, "hints", lambda m, d, s, n: {e: [] for e in d}),
            self.assertRaises(ValueError),
        ):
            proof.optimum(case, 100)

    def test_prices_are_reused_only_for_an_identical_model(self):
        case = large.generate(918733, "base")
        value = proof.optimum(case)
        fees = {k: (fee, rate + 1) for k, (fee, rate) in case.prices.items()}
        changed = case._replace(prices=fees)
        with patch.object(
            large, "references", return_value={large.digest(case): value}
        ):
            self.assertEqual(large.optimum(case), value)
            self.assertEqual(large.optimum(changed), value + sum(case.supply))

    def test_replay_rejects_changed_input_and_both_incorrect_costs(self):
        suite, seed = "base", 175847
        case = large.generate(seed, suite)
        digest = large.digest(case)
        value = proof.optimum(case)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "reference.tsv"
            for key, amount in (
                (digest, value),
                ("bad", value),
                (digest, value + 1),
                (digest, value - 1),
            ):
                with path.open("w") as f:
                    writer = csv.writer(f, delimiter="\t")
                    writer.writerow(large.FIELDS)
                    writer.writerow((suite, seed, key, amount))
                if key == digest and amount == value:
                    self.assertEqual(large.replay(path), 1)
                else:
                    with self.assertRaises(ValueError):
                        large.replay(path)


if __name__ == "__main__":
    unittest.main()
