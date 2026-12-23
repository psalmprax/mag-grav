import json
from pathlib import Path
import unittest

from omega.phase_design import certificate, plan, run


class PhaseTests(unittest.TestCase):
    def test_touches_and_broken_backend(self):
        self.assertEqual(plan([[0, 2, 4]], [1])["worst"], 2)
        self.assertEqual(certificate([[0, 2, 4]], [1], [0])["inseparable"], [(0, 1), (1, 2)])
        with self.assertRaises(ArithmeticError):
            plan([[0, 2]], [1], lambda *args: ((1, 0),))
        with self.assertRaises(ValueError):
            plan([[0, 2]], [-1])

    def test_minimum_panel(self):
        r = certificate([[0, 0, 5, 5], [0, 5, 0, 5]], [1, 1], [0, 1])
        self.assertEqual(r["panel"], (0, 1))
        self.assertEqual(r["smaller_panel_min_pairs"], [2])

    def test_simulation(self):
        result = run()
        self.assertFalse(result["physical_success"])
        s = result["scenarios"][-1]["policies"]
        self.assertEqual(len(s["original"]["fixed_design"]["inseparable"]), 2)
        cert = s["plus_decay"]["fixed_design"]
        self.assertEqual(len(cert["panel"]), 3)
        self.assertEqual(cert["replays"], 648)
        self.assertGreater(cert["min_separation_ticks"], 0)
        stored = json.loads(Path(__file__).with_name("phase_design_results.json").read_text())
        self.assertEqual(stored["scenarios"], json.loads(json.dumps(result["scenarios"])))


if __name__ == "__main__":
    unittest.main()
