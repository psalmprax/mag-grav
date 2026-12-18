import unittest
from fractions import Fraction as Q
from math import sqrt,pi
import numpy as np
from omega.r4 import *


class TestR4(unittest.TestCase):
    def test_schwarzschild_limit(self):
        r=10.; a=kerr_orbit(C*C,r,0)
        self.assertAlmostEqual(a['omega'],C/r**1.5)
        self.assertAlmostEqual(a['radial_squared']/a['omega']**2,.4)
        self.assertAlmostEqual(a['clock'],sqrt(.7))
        self.assertEqual(a['nodal_rate'],0)

    def test_spin(self):
        a=kerr_orbit(C*C,6,.5); b=kerr_orbit(C*C,6,-.5)
        self.assertTrue(a['stable']); self.assertFalse(b['stable'])
        self.assertGreater(a['nodal_rate'],0); self.assertLess(b['nodal_rate'],0)
        with self.assertRaises(ValueError): kerr_orbit(C*C,1,0)

    def test_loop_axis(self):
        R=.2; I=3.; z=np.array([0.,.1,.5])
        v=loop_field(R,I,np.c_[z*0,z*0,z])
        np.testing.assert_allclose(v[:,2],MU0*I*R**2/(2*(R**2+z**2)**1.5),rtol=1e-13)
        np.testing.assert_allclose(v[:,:2],0,atol=1e-20)

    def test_loop_convergence_and_symmetry(self):
        p=[[.17,.02,.025],[-.17,-.02,.025]]
        a=loop_field(.2,1,p,64); b=loop_field(.2,1,p,128); c=loop_field(.2,1,p,256)
        self.assertLess(np.linalg.norm(b-c),np.linalg.norm(a-b))
        np.testing.assert_allclose(c[0],c[1]*[-1,-1,1],rtol=1e-12)
        with self.assertRaises(ValueError): loop_field(.2,1,[[.2,0,0]])

    def test_reservoir(self):
        a=Reservoir(100,50,.8,.5); b,h=a.exchange(16)
        self.assertEqual(b.remaining,30); self.assertEqual(h,4)
        c,h=b.exchange(-100); self.assertEqual(c.remaining,80); self.assertEqual(h,50)
        d,h=c.exchange(-100); self.assertEqual(d.remaining,100); self.assertEqual(h,80)
        with self.assertRaises(ValueError): a.exchange(41)

    def test_discovery(self):
        f=lambda r,s:(2+3*s)/r**2+Q(1,2)*s*s
        a=[('a',str(i),r,s,f(r,s)) for i,(r,s) in enumerate((Q(r),Q(s,2)) for r in (1,2,3) for s in (0,1,2))]
        b=[('b','1',Q(4),Q(1,3),f(Q(4),Q(1,3))),('b','2',Q(5),Q(2,3),f(Q(5),Q(2,3)))]
        d=discover(a,b)
        self.assertEqual(d['tested'],63)
        self.assertEqual(d['candidates'],((((-2,0),(-2,1),(0,2)),(Q(2),Q(3),Q(1,2))),))
        self.assertFalse(discover(a,[('b','1',Q(4),Q(1,3),99)])['candidates'])
        with self.assertRaises(ValueError): discover(a,[('a','99',Q(4),Q(1,3),0)])

    def test_rank_and_exactness(self):
        self.assertIsNone(solve_exact([[Q(1),Q(1)],[Q(2),Q(2)]],[Q(1),Q(2)]))
        with self.assertRaises(ValueError): rat(.1)
        self.assertFalse(discover([('a','1',1,0,1)],[('b','1',2,0,2)])['physical_success'])
