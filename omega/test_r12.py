import unittest
from fractions import Fraction as Q
import numpy as np
from omega.r12 import G, finite_response, Observation, infer, mission_screen


class TestR12(unittest.TestCase):
    def test_pair_and_gradient(self):
        a=[2]; b=[3]; x=[[0,0,0]]; y=[[0,0,2]]
        d=finite_response(a,x,b,y,1)
        self.assertAlmostEqual(d['newton']['force_a'][2]/G,1.5)
        self.assertAlmostEqual(d['unit_alpha']['force_a'][2]/G,1.5*3*np.exp(-2))
        h=1e-5
        l=finite_response(a,x,b,[[0,0,2-h]],1); r=finite_response(a,x,b,[[0,0,2+h]],1)
        for key in ('newton','unit_alpha'):
            grad=-(r[key]['potential']-l[key]['potential'])/(2*h)
            self.assertAlmostEqual(grad/d[key]['force_b'][2],1,places=8)
    def test_finite_reciprocity(self):
        rng=np.random.default_rng(42); x=rng.normal(size=(8,3)); y=rng.normal(size=(9,3))+[0,0,6]
        d=finite_response(np.arange(1,9),x,np.arange(1,10),y,3)
        for k in ('newton','unit_alpha'):
            np.testing.assert_allclose(d[k]['force_residual'],0,atol=1e-22)
            np.testing.assert_allclose(d[k]['torque_residual'],0,atol=1e-22)
        z=finite_response([1],[[0,0,0]],[1],[[0,0,1]],1,0)
        np.testing.assert_array_equal(z['unit_alpha']['force_a'],0)
    def test_sphere(self):
        # Integrate uniform sphere using Gauss nodes in radius/cos(theta) and azimuth.
        g,w=np.polynomial.legendre.leggauss(8); points=[]; masses=[]
        for rr,wr in zip((g+1)/2,w/2):
            for mu,wm in zip(g,w):
                for t in np.arange(8)*2*np.pi/8:
                    points.append([rr*np.sqrt(1-mu*mu)*np.cos(t),rr*np.sqrt(1-mu*mu)*np.sin(t),rr*mu]); masses.append(3*rr*rr*wr*wm/16)
        self.assertAlmostEqual(sum(masses),1)
        d=finite_response([1],[[0,0,3]],masses,points,1)
        self.assertAlmostEqual(d['newton']['force_a'][2]/(-G/9),1,places=6)
        factor=3*(np.cosh(1)-np.sinh(1))*4*np.exp(-3)
        self.assertAlmostEqual(d['unit_alpha']['force_a'][2]/(-G/9),factor,places=6)
    def test_negative_alpha(self):
        a=[Observation('a','1','x',(-10,-10),(-2,-2),(-2,0))]
        b=[Observation('b','1','y',(-5,-5),(-1,-1),(-1,0))]
        r=infer(a,b,100)
        self.assertEqual(r[0]['training'],(-5,-4)); self.assertEqual(r[0]['holdout_robust'],(-5,-4)); self.assertIsNone(r[1]['training'])
        self.assertEqual(mission_screen(r,(-10,-10),(-2,-2),1)['conditional_force_regions'],(None,None))
        self.assertEqual(mission_screen(r,(-10,-10),(-3,-3),1)['conditional_force_regions'],((-5,-4),None))
    def test_uncertainty(self):
        a=[Observation('a','1','x',(0,0),(1,1),(1,3))]
        b=[Observation('b','1','y',(0,1),(1,2),(2,4))]
        r=infer(a,b,10)[1]
        self.assertEqual(r['training'],(1,3)); self.assertEqual(r['holdout_compatible'],(1,3)); self.assertIsNone(r['holdout_robust']); self.assertFalse(r['all_training_robust'])
    def test_positive_and_zero_response(self):
        a=[Observation('a','1','x',(1,1),(0,0),(1,1))]
        b=[Observation('b','1','y',(0,0),(2,2),(2,4))]
        r=infer(a,b,10)
        self.assertIsNone(r[0]['holdout_compatible']); self.assertEqual(r[1]['holdout_robust'],(1,2))
        self.assertEqual(mission_screen(r,(0,0),(3,4),5)['conditional_force_regions'],(None,(Q(5,3),2)))
    def test_random_interval_replay(self):
        import random
        rng=random.Random(42)
        for _ in range(100):
            box=lambda: tuple(sorted(rng.randint(-4,4) for _ in range(2)))
            a=Observation('a','1','x',box(),box(),box()); b=Observation('b','1','y',box(),box(),box())
            out=infer([a],[b],5)
            def check(d,x,robust):
                values=[v+x*w for v in d.baseline for w in d.response]
                lo,hi=d.observed
                return lo<=min(values) and max(values)<=hi if robust else min(values)<=hi and max(values)>=lo
            for i in range(-10,11):
                x=Q(i,2); d=out[int(x>=0)]
                for key,expected in [('training',check(a,x,False)),('holdout_compatible',check(a,x,False) and check(b,x,False)),('holdout_robust',check(a,x,False) and check(b,x,True)),('joint_robust',check(a,x,True) and check(b,x,True))]:
                    r=d[key]; self.assertEqual(r is not None and r[0]<=x<=r[1],expected,(a,b,x,key))
    def test_domains(self):
        with self.assertRaises(ValueError): finite_response([1],[[0,0,0]],[1],[[0,0,0]],1)
        with self.assertRaises(ValueError): Observation('a','1','x',(0.,0),(1,1),(0,1))
        a=[Observation('a','1','x',(0,0),(1,1),(0,1))]
        with self.assertRaises(ValueError): infer(a,a,10)
        self.assertFalse(mission_screen(infer(a,[Observation('b','1','y',(0,0),(1,1),(0,1))],10),(0,0),(1,1),2)['physical_success'])
