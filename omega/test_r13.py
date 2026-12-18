import unittest
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from omega.r13 import *

class TestR13(unittest.TestCase):
    def test_exp(self):
        with localcontext() as c:
            c.prec=100
            for x in (Q(0),Q(1,17),Q(1),Q(7,3),Q(20),Q(64),Q(1000)):
                lo,hi=exp_negative(x,64); v=(-Decimal(x.numerator)/Decimal(x.denominator)).exp()
                dec=lambda q: Decimal(q.numerator)/Decimal(q.denominator)
                self.assertTrue(dec(lo)<=v<=dec(hi))
                self.assertLessEqual(hi-lo,Q(2,2**64))
    def test_sqrt(self):
        for x in (Q(1),Q(2),Q(1,7),Q(12345)):
            l,h=sqrt_bounds(x,64); self.assertTrue(l*l<=x<=h*h)
        with self.assertRaises(ValueError): sqrt_bounds(Q(1,2**126),32)
    def test_pair(self):
        a=((2,(0,0,0)),); b=((3,(0,0,2)),)
        d=response(a,b,1,1)
        self.assertEqual(d['newton'][2],(G*Q(3,2),)*2)
        self.assertEqual(d['newton_potential'],(-3*G,)*2)
        self.assertEqual(d['unit_alpha_potential'],d['activation_derivative'])
        self.assertEqual(response(a,b,1,0)['unit_alpha'][2],(0,0))
        with self.assertRaises(ValueError): response(a,a,1,1)
    def test_float_control(self):
        from omega.r12 import finite_response
        a=((2,(0,0,0)),(3,(1,0,0))); b=((4,(0,1,2)),(5,(0,0,3)))
        d=response(a,b,2,Q(1,2),40); e=finite_response([2,3],[[0,0,0],[1,0,0]],[4,5],[[0,1,2],[0,0,3]],2,.5)
        for key in ('newton','unit_alpha'):
            for (lo,hi),v in zip(d[key],e[key]['force_a']):
                self.assertTrue(float(lo)-1e-24<=v<=float(hi)+1e-24)
    def test_precision(self):
        a=((2,(0,0,0)),); b=((3,(1,0,2)),)
        x=response(a,b,1,1,32); y=response(a,b,1,1,80)
        for key in ('newton','unit_alpha'):
            for (l,h),(ll,hh) in zip(x[key],y[key]): self.assertTrue(l<=ll<=hh<=h)
    def test_cycle(self):
        a=((1,(0,0,0)),); b=((2,(0,0,1)),); c=((2,(0,0,2)),)
        d=activation_cycle(a,b,c,1,-2,0,1)
        self.assertGreater(d['net_activation_work'][0],0)
        self.assertEqual(d['net_translation_work'],scale(d['net_activation_work'],-1))
        self.assertEqual(d['closed_cycle_work'],(0,0))
        self.assertEqual(activation_cycle(a,b,b,1,2,0,0)['net_activation_work'],(0,0))
    def test_pipeline(self):
        a=((1,(0,0,0)),); b=((1,(0,0,-1)),)
        # Broad synthetic observation accepts Newtonian-only model and rejects a
        # physically enormous target; no empirical observation asserted.
        tr=Condition('a','1','train',a,b,0,(0,0),(-G,0))
        ho=Condition('b','1','hold',a,((1,(0,0,-2)),),0,(0,0),(-G,0))
        mi=Condition('c','1','mission',a,b,1,(0,0),(-1,1))
        d=screen([tr],[ho],mi,1,10,1)
        self.assertFalse(d['mission']['force_feasible']); self.assertFalse(d['physical_success'])
        with self.assertRaises(ValueError): screen([tr],[ho],ho,1,10,1)
    def test_pipeline_hypothetical(self):
        a=((1,(0,0,0)),); b=((10**10,(0,0,-1)),)
        tr=Condition('a','1','train',a,b,1,(0,0),(1,2))
        ho=Condition('b','1','hold',a,b,Q(1,2),(0,0),(0,1))
        mi=Condition('c','1','mission',a,b,1,(0,0),(-1,2))
        d=screen([tr],[ho],mi,1,10,1)
        self.assertTrue(d['mission']['force_feasible']); self.assertFalse(d['physical_success'])

    def test_range_discovery(self):
        a=((1,(0,0,0)),)
        def d(lab,r,obs): return Condition(lab,'1',lab,a,((10**10,(0,0,-r)),),1,(0,0),obs)
        tr=d('train',1,(Q(129,100),Q(131,100)))
        ho=d('holdout',2,(Q(10,100),Q(11,100)))
        mi=d('mission',3,(-1,1))
        result=scan_ranges([tr],[ho],mi,(Q(1,2),1,2),10,Q(1,10))
        self.assertEqual(result['compatible_ranges'],(1,)); self.assertTrue(result['unique_on_grid'])
        self.assertFalse(any(x['mission']['force_feasible'] for _,x in result['results']))
        duplicate=Condition('other','1','other',tr.onboard,tr.source,tr.activation,tr.other_vertical,tr.observed)
        with self.assertRaises(ValueError): screen([tr],[duplicate],mi,1,10,1)
