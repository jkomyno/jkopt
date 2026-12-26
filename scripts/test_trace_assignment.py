"""Consistency checks for GPU buffer accounting."""

import unittest

from trace_assignment import summarize


class Trace(unittest.TestCase):
    def setUp(self):
        self.events = []
        self.rows = []
        for i in range(2):
            for mode in ("cold", "session"):
                self.events.append(f"EV begin 64 {i} {mode}")
                if mode == "cold" or i == 0:
                    self.events += ["EV engine 1", "EV upload 128", "EV reserve 256"]
                self.events += ["EV recenter 1", "EV write 16", "EV read 8", "EV end 10"]
                self.rows.append(dict(size="64", mode=mode, round=str(i), device="wgpu",
                                      status="Optimal", checked="true", iterations="10"))
                if mode == "cold":
                    self.events.append("EV drop 1")
        self.events.append("EV drop 1")

    def test_persistent_matrices_and_fresh_writes(self):
        cold, reused = summarize(self.events, self.rows)
        self.assertEqual((cold["matrix_bytes"], reused["matrix_bytes"]), (256, 128))
        self.assertEqual((cold["engines"], reused["engines"]), (2, 1))
        self.assertEqual((cold["write_bytes"], reused["write_bytes"]), (32, 32))
        self.assertEqual(reused["iterations"], 20)

    def test_incomplete_or_rebuilt_session(self):
        with self.assertRaises(ValueError):
            summarize(self.events[:-1], self.rows)
        self.events.insert(-2, "EV engine 1")
        with self.assertRaises(ValueError):
            summarize(self.events, self.rows)

    def test_missing_or_unchecked_solution(self):
        with self.assertRaises(ValueError):
            summarize(self.events, self.rows[:-1])
        self.rows[0]["checked"] = "false"
        with self.assertRaises(ValueError):
            summarize(self.events, self.rows)


if __name__ == "__main__":
    unittest.main()
