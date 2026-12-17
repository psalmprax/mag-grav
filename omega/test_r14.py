import unittest
from fractions import Fraction as Q
from decimal import Decimal,localcontext
from omega.r14 import *


def point(m,z): return Cell(m,((0,0),(0,0),(z,z)))


def sample(lab,z,obs,s=1): return Sample(lab,lab,(point(1,0),),(point(10**10,-z),),s,(0,0),obs)


class TestR14(unittest.TestCase):
    def test_exp(self):
        with localcontext() as c:
            c.prec=90
            for x in (Q(0),Q(1,7),Q(1),Q(7,3),Q(20),Q(100)):
                l,h=exp_bound(x,64); d=lambda v:Decimal(v.numerator)/Decimal(v.denominator)
                self.assertTrue(d(l)<=(-d(x)).exp()<=d(h))
    def test_point(self):
        f=response([point(1,0)],[point(2,-2)],(1,1),1)
        self.assertEqual(f['newton'][2],(-G/2,-G/2))
        self.assertEqual(response([point(1,0)],[point(2,-2)],(1,1),0)['unit_alpha'][2],(0,0))
    def test_continuous_support(self):
        a=Cell(1,((0,0),(0,0),(0,0))); b=Cell(2,((-Q(1,4),Q(1,4)),(-Q(1,4),Q(1,4)),(-3,-2)))
        bound=response([a],[b],(1,2),1)
        for x in (-Q(1,4),0,Q(1,4)):
            for z in (-3,-Q(5,2),-2):
                v=Cell(2,((x,x),(0,0),(z,z)))
                for lam in (1,Q(3,2),2):
                    d=response([a],[v],(lam,lam),1)
                    for key in ('newton','unit_alpha'):
                        for (l,h),(ll,hh) in zip(bound[key],d[key]): self.assertTrue(l<=ll<=hh<=h)
        with self.assertRaises(ValueError): response([a],[a],(1,2),1)
    def test_subdivision(self):
        a=point(1,0); b=Cell(2,((0,0),(0,0),(-3,-1)))
        c=[Cell(1,((0,0),(0,0),(-3,-2))),Cell(1,((0,0),(0,0),(-2,-1)))]
        x=response([a],[b],(1,1),1); y=response([a],c,(1,1),1)
        for key in ('newton','unit_alpha'):
            l,h=x[key][2]; ll,hh=y[key][2]; self.assertTrue(l<=ll<=hh<=h); self.assertLess(hh-ll,h-l)
    def test_range_cover(self):
        a=sample('a',1,(Q(129,100),Q(131,100))); b=sample('b',2,(Q(10,100),Q(11,100)))
        r=range_search([a],[b],(Q(1,2),2),10,5)
        self.assertEqual(r[0][0][0],Q(1,2)); self.assertEqual(r[-1][0][1],2)
        self.assertTrue(all(x[0][1]==y[0][0] for x,y in zip(r,r[1:])))
        self.assertTrue(any(l<=1<=h and v[0][0] is not None for (l,h),v in r))
        self.assertTrue(any(all(c is None for c,_ in v) for _,v in r))
        self.assertTrue(all(not (l<=1<=h) for (l,h),v in r if all(c is None for c,_ in v)))
    def test_budget(self):
        s=sample('mission',1,(-10,10)); a=mission(s,(1,1),(-4,-4),1,0,10,1,1,2)
        self.assertTrue(a['conditional_feasible']); self.assertGreater(a['activation_work'][0],0)
        b=mission(s,(1,1),(-4,-4),1,0,1,1,1,2)
        self.assertTrue(b['force_certified']); self.assertFalse(b['budget_certified']); self.assertFalse(b['physical_success'])
    def test_domain(self):
        with self.assertRaises(ValueError): Cell(0,((0,0),)*3)
        with self.assertRaises(ValueError): response([point(1,0)],[point(1,1)],(0,1),1)
        a=sample('a',1,(0,1))
        with self.assertRaises(ValueError): range_search([a],[a],(1,2),10)

    def test_integrated_mission(self):
        a=sample('a',1,(Q(129,100),Q(131,100))); b=sample('b',2,(Q(10,100),Q(11,100)))
        m=sample('mission',1,(-10,10))
        args=([a],[b],m,(1,1),10,1,0)
        good=certified_missions(*args,10,1,1,2)
        self.assertTrue(good['conditional_feasible']); self.assertFalse(good['physical_success'])
        self.assertFalse(certified_missions(*args,1,1,1,2)['conditional_feasible'])
        far=sample('far',3,(-10,10))
        self.assertFalse(certified_missions([a],[b],far,(Q(1,2),2),10,Q(1,10),0,100,1,0,1,5)['conditional_feasible'])
