import copy
from unittest import TestCase
from metrology.paired_latency import design, digest, decide


class PairedLatencyTests(TestCase):
    def setUp(self):
        self.plan = design([str(i) for i in range(24)], ["a", "b", "c"], 756)
        self.lock = digest(self.plan)
        self.rows = [dict(input=k, order=o.copy(), ns=dict(base=100, fixed=80, trial=60),
                          output=dict.fromkeys(o, 'a'*64))
                     for k, o in zip(self.plan["inputs"], self.plan["orders"])]

    def test_promote_and_revert(self):
        self.assertEqual(decide(self.plan, self.lock, self.rows)["winner"], "trial")
        for r in self.rows[:2]:
            r["ns"]["trial"] = 101
        self.assertEqual(decide(self.plan, self.lock, self.rows)["winner"], "fixed")
        for r in self.rows:
            r["ns"]["fixed"] = 99
        self.assertEqual(decide(self.plan, self.lock, self.rows)["winner"], "base")

    def test_reject_bad_trials(self):
        for mutation in [lambda r: r.pop(), lambda r: r.reverse(),
                         lambda r: r[0]["output"].update(trial='0'*64),
                         lambda r: r[0]["ns"].update(base=True),
                         lambda r: r[0]["order"].reverse()]:
            rows = copy.deepcopy(self.rows)
            mutation(rows)
            with self.assertRaises(ValueError):
                decide(self.plan, self.lock, rows)
        self.plan["methods"][0] = 'altered'
        with self.assertRaises(ValueError):
            decide(self.plan, self.lock, self.rows)
