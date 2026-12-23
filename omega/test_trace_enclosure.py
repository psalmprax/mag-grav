import unittest
from fractions import Fraction as Q
from omega.trace_enclosure import _energy_interval, enclose
from omega.continuous_energy import RATE_SCALE


class TraceTests(unittest.TestCase):
    def test_exact_common_offset(self):
        # Both intervals fit separately; no shared offset can explain both.
        self.assertIsNone(_energy_interval((Q(4),Q(4)), Q(1),
                          [(Q(5),Q(1),Q(1),Q(0)),(Q(3),Q(1),Q(1),Q(0))]))
        self.assertEqual(_energy_interval((Q(3),Q(5)),Q(0),
                          [(Q(4),Q(1),Q(1),Q(0))]),(4,4))

    def test_containment_and_budget(self):
        from math import exp
        for rate in (.8, .97, 1.2):
            times = [0,160,285,450]
            reads = [f'{4.003*exp(-.004*rate*t)+.0005:.10f}' for t in times]
            for budget in (1,4095):
                r = enclose(times,reads,noise='0.01',budget=budget)
                self.assertTrue(any(x<=rate*RATE_SCALE<=z for x,z in r['intervals']))
                self.assertEqual(bool(r['pending']),budget==1)

    def test_inconsistent(self):
        self.assertEqual(enclose([0,200],['10','1'])['status'],'inconsistent')
        with self.assertRaises(ValueError):
            enclose([0,200],[4,'1'],power='-1')
