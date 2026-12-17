import unittest
from dataclasses import replace
from math import fsum
from edfi.multilayer import candidates, CU, AL, CER
from edfi.stack_search import match, orders, scenarios, search, benchmark


class TestStackSearch(unittest.TestCase):
    def test_match(self):
        c=candidates()
        for a in c.values():
            b=match(a,c['A'])
            self.assertAlmostEqual(fsum(x.thickness for x in b),.0015,places=14)
            self.assertAlmostEqual(fsum(x.thickness*x.density for x in b),7.765,places=12)
            self.assertTrue(all(x.thickness>0 for x in b))

    def test_infeasible(self):
        with self.assertRaises(ValueError): match((CU,CER,AL),(replace(CU,density=1),))
        with self.assertRaises(ValueError): match((CU,CER),(CU,))

    def test_orders(self):
        a=candidates()['D']; b=list(orders(a))
        self.assertEqual(len(b),24)
        self.assertEqual(len(set(b)),24)
        self.assertTrue(all(sorted(x.name for x in s)==sorted(x.name for x in a) for s in b))
        with self.assertRaises(ValueError): list(orders((CU,AL)))

    def test_scenarios(self):
        a=list(scenarios(candidates()['D']))
        self.assertEqual([x[0].mur for x in a],[2,10,50])
        self.assertEqual(a[0][1:],a[2][1:])

    def test_search(self):
        a=search(candidates()['D'],(1000,))
        self.assertEqual(len(a),24)
        self.assertTrue(all(0<x.worst_amplitude<=1 and x.max_absorption>=0 for x in a))
        self.assertEqual(a,sorted(a,key=lambda x:(-x.worst_amplitude,x.max_absorption,x.order)))
        with self.assertRaises(ValueError): search(candidates()['A'],())

    def test_benchmark(self):
        a=benchmark()
        self.assertEqual([len(a[x]) for x in 'ABCD'],[2,6,6,24])
        for scores in a.values():
            self.assertTrue(all(abs(x.areal_mass-7.765)<1e-12 for x in scores))
