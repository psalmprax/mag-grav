from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from omega import phase_policy as policy


class PolicyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = json.loads(Path(policy.__file__).with_name("phase_policy.json").read_text())

    def test_bounds_and_fine_replay(self):
        result = policy.verify(self.record)
        self.assertEqual(result["first"], 3)
        self.assertEqual(result["excluded_first_actions"], 127)
        self.assertEqual(result["fine_sign_combinations"], 216)
        self.assertEqual(result["cells_checked"], 59)
        self.assertFalse(result["physical_success"])

    def test_faults(self):
        table, digest = policy.problem()
        with patch.object(policy, "problem", return_value=(table, digest)):
            for change in ("missing", "no_followup", "misbound", "repeat", "spurious"):
                data = deepcopy(self.record)
                p = data["policy"]
                if change == "missing":
                    del p["blocked"]["0"]
                if change == "no_followup":
                    p["branches"] = []
                if change == "misbound":
                    data["problem"] = "0"*64
                if change == "repeat":
                    p["branches"][0]["second"] = p["first"]
                if change == "spurious":
                    p["blocked"]["0"] = [0, 0]
                with self.assertRaises(ValueError):
                    policy.verify(data)

    def test_impossible_measurement(self):
        with self.assertRaises(ValueError):
            policy.decide(self.record["policy"], set())


if __name__ == "__main__":
    unittest.main()
