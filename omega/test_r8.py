import unittest
from fractions import Fraction as Q
from omega.r8 import *

C=(((-2,1),Q(1)),((0,1),Q(-4)),((0,2),Q(3)))
def datum(lab,i,r,s,e=Q(0)):
    fr=-1/r**2+2*s/r**3; fs=-1/r**2-6*s+4
    return BoxSample(lab,str(i),r,s,(fr-e,fr+e),(fs-e,fs+e))

class TestR8(unittest.TestCase):
    def test_exact_joint(self):
        a=[datum('a',i,Q(r),Q(s,2)) for i,(r,s) in enumerate(((1,1),(2,1),(3,2)))]; b=[datum('b',0,Q(4),Q(1,3))]
        res=uncertain(a,b)
        self.assertEqual(len(res),8)
        self.assertEqual([x['training_vertices'] for x in res if x['robust']],[((Q(1),Q(-4),Q(3)),)])
        bad=[BoxSample('b','bad',4,Q(1,3),(99,99),(99,99))]
        self.assertFalse(any(x['compatible'] for x in uncertain(a,bad)))
    def test_uncertain(self):
        a=[BoxSample('a','1',1,0,(-1,-1),(1,3))]; b=[BoxSample('b','1',2,0,(Q(-1,4),Q(-1,4)),(2,2))]
        r=uncertain(a,b,((0,1),),max_terms=1)[1]
        self.assertTrue(r['compatible']); self.assertFalse(r['robust']); self.assertEqual(r['predictions'],(((Q(-1,4),Q(-1,4)),(Q(1),Q(3))),))
    def test_null(self):
        a=[BoxSample('a','1',1,0,(-1,-1),(0,0))]; b=[BoxSample('b','1',2,1,(Q(-1,4),Q(-1,4)),(0,0))]
        self.assertTrue(uncertain(a,b,((0,1),),max_terms=1)[0]['robust'])
        with self.assertRaises(ValueError): uncertain(a,a,((0,1),),max_terms=1)
    def test_neighborhood(self):
        out=neighborhood(C,(Q(999,1000),Q(1001,1000)),(Q(499,1000),Q(501,1000)))
        self.assertTrue(out['uniform_positive']); self.assertGreater(out['determinant_lower'],0)
        self.assertFalse(neighborhood(C,(Q(1,2),2),(0,1))['uniform_positive'])
    def test_interval_enclosure(self):
        out=neighborhood(C,(Q(99,100),Q(101,100)),(Q(49,100),Q(51,100)))
        u=potential(C)
        for r in (Q(99,100),Q(1),Q(101,100)):
            for s in (Q(49,100),Q(1,2),Q(51,100)):
                for (lo,hi),(x,y) in zip(out['hessian'],((R,R),(R,S),(S,S))):
                    v=Q(sp.diff(u,x,y).subs({R:sp.Rational(r),S:sp.Rational(s)})); self.assertTrue(lo<=v<=hi)
    def test_field(self):
        self.assertEqual(len(field_actions()),25)
        a=field_model((0,3),(1,2)); p,q=sp.symbols('phi chi',real=True)
        self.assertEqual(a['box_sources'],(-2*p-4*p*q*q,-4*p*p*q)); self.assertEqual(a['principal_speed'],1)
        with self.assertRaises(ValueError): field_model((0,),(-1,))
    def test_bad_domains(self):
        with self.assertRaises(ValueError): neighborhood(C,(0,1),(0,1))
        with self.assertRaises(ValueError): BoxSample('a','1',1,0,(1,0),(0,1))
        with self.assertRaises(ValueError): field_model((9,),(1,))
    def test_field_discovery(self):
        def d(lab,i,p,q): return (lab,str(i),p,q,-2*p-4*p*q*q,-4*p*p*q)
        a=[d('a',i,Q(p),Q(q)) for i,(p,q) in enumerate(((1,1),(2,1),(1,2),(2,3)))]; b=[d('b',0,Q(3),Q(2))]
        self.assertEqual(discover_fields(a,b),(dict(support=(0,3),coefficients=(Q(1),Q(2)),holdout=True,physical_success=False),))
        self.assertFalse(any(x['holdout'] for x in discover_fields(a,[('b','0',3,2,99,99)])))
