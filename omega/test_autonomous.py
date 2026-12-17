import unittest
from fractions import Fraction as Q
from omega.autonomous import *


def data(lab, pairs):
    return [Observation(lab,str(i),r,s,s/(1+r*r),s/(1+r*r)) for i,(r,s) in enumerate(pairs)]


class TestAutonomous(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = data('a',[(Q(r),Q(s,2)) for r in (1,2,3) for s in (0,1,2)])
        cls.b = data('b',[(Q(4),Q(1,3)),(Q(5),Q(2,3))])
        cls.p = propose(cls.a)

    def test_compositional_recovery(self):
        result = replay(self.a,self.b,self.p)
        self.assertTrue(any(x['robust'] and sp.cancel(symbolic(x['tree'])-S/(1+R*R))==0 for x in result))
        self.assertTrue(all(not x['physical_success'] for x in result))

    def test_holdout_reject(self):
        b = [Observation('b','1',4,Q(1,3),99,99)]
        self.assertFalse(any(x['robust'] for x in replay(self.a,b,self.p)))
        with self.assertRaises(ValueError): replay(self.a,self.a,self.p)

    def test_tamper(self):
        with self.assertRaises(ValueError): replay(self.a,self.b,dict(self.p,tested=0))

    def test_domain(self):
        for t in grammar():
            self.assertLessEqual(validate(t),7)
            self.assertGreaterEqual(value(t,Q(1),Q(0)),0)
        with self.assertRaises(ValueError): validate(('/', 'r', 's'))

    def test_reference(self):
        r = replay(self.a,self.b,self.p, references=(('/', 's', ('+', '1', ('*','r','r'))),))
        self.assertTrue(any(x['robust'] and x['reference_equivalent'] for x in r))

    def test_reciprocity(self):
        _,f1,f2,res,mode = reciprocal_potential(('/', 's', ('+', '1', ('*','r','r'))))
        self.assertEqual(res,0); self.assertNotEqual(f1,0); self.assertNotEqual(mode,0)

    def test_exact_external_contract(self):
        def mm(a,b): return [[sum(x*y[0] for x,y in zip(row,b))] for row in a]
        self.assertEqual(axiom_replay(mm,[[1,Q(1,2)]],[2,4]),[[4]])
        with self.assertRaises(ArithmeticError): axiom_replay(lambda a,b:[[4.0]],[[1]],[4])
