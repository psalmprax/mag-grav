from unittest import TestCase
from metrology.factorial_latency import ARMS, design, evaluate, digest


class FactorTests(TestCase):
    def test_separate_gain_and_tamper(self):
        p = design([str(i) for i in range(24)], {x:x for x in ARMS}, 915)
        rows = [dict(input=i, order=o.copy(), ns=dict(control=100, layout=90, prefix=50, both=49),
                     output=dict.fromkeys(ARMS, 'c'*64)) for i,o in zip(p["inputs"], p["orders"])]
        lock = digest(p)
        self.assertEqual(evaluate(p, lock, rows)["eligible"], "prefix")
        for r in rows:
            r["ns"]["both"] = 40
        self.assertEqual(evaluate(p, lock, rows)["eligible"], "both")
        rows[-1]["output"]["layout"] = 'a'*64
        with self.assertRaises(ValueError):
            evaluate(p, lock, rows)
        with self.assertRaises(ValueError):
            evaluate(p, lock, rows[:23])
