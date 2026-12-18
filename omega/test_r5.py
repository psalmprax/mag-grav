import unittest
from dataclasses import replace
from fractions import Fraction as Q
import numpy as np
from omega.r5 import Loop, interaction, onboard_step, interval_search
from omega.r4 import Reservoir


class TestR5(unittest.TestCase):
    def test_coaxial(self):
        a=Loop((0,0,0),(0,0,1),.2,2); b=Loop((0,0,.1),(0,0,1),.15,3)
        r=interaction(a,b)
        self.assertGreater(r['force_a'][2],0)
        np.testing.assert_allclose(r['force_residual'],0,atol=1e-17)
        np.testing.assert_allclose(r['torque_residual'],0,atol=1e-17)
        e=1e-5
        d=(interaction(a,replace(b,center=(0,0,.1+e)))['mutual_H']-interaction(a,replace(b,center=(0,0,.1-e)))['mutual_H'])/(2*e)
        self.assertAlmostEqual(r['force_b'][2]/(a.current*b.current*d),1,places=7)
        np.testing.assert_allclose(interaction(a,replace(b,current=-3))['force_a'],-r['force_a'])

    def test_tilted(self):
        a=Loop((0,0,0),(0,0,1),.2,2); b=Loop((.02,.04,.3),(.3,.4,1),.15,3)
        r=interaction(a,b,256); s=interaction(a,b,128)
        np.testing.assert_allclose(r['force_residual'],0,atol=1e-17)
        np.testing.assert_allclose(r['torque_residual'],0,atol=1e-17)
        np.testing.assert_allclose(r['force_a'],s['force_a'],rtol=1e-10)
        np.testing.assert_allclose(r['torque_a'],s['torque_a'],rtol=1e-10,atol=1e-20)
        with self.assertRaises(ValueError): interaction(a,a)

    def test_onboard_transaction(self):
        class Fake:
            def step(self,s,dt,v): return s+1,dict(drive_J=v*dt,total_residual_J=0.)
        b=Reservoir(10,5,.8,.5)
        s,c,l=onboard_step(Fake(),0,b,1,2)
        self.assertEqual(s,1); self.assertEqual(c.remaining,2.5); self.assertEqual(l['conversion_heat_J'],.5)
        self.assertEqual(l['onboard_residual_J'],0)
        with self.assertRaises(ValueError): onboard_step(Fake(),s,c,1,3)
        self.assertEqual(c.remaining,2.5)
        _,d,l=onboard_step(Fake(),s,c,1,-2); self.assertEqual(d.remaining,3.5)

    def test_interval_search(self):
        f=lambda r,s:(2+3*s)/r**2+s*s/2
        a=[('a',str(i),r,s,f(r,s),f(r,s)) for i,(r,s) in enumerate((Q(r),Q(s,2)) for r in (1,2) for s in (0,1,2))]
        b=[('b','1',Q(3),Q(1,3),f(Q(3),Q(1,3)),f(Q(3),Q(1,3)))]
        out=interval_search(a,b); self.assertEqual(len(out),7)
        self.assertEqual([x['training_vertices'] for x in out if x['robust']],[((Q(2),Q(3),Q(1,2)),)])
        self.assertFalse(any(x['compatible'] for x in interval_search(a,[('b','1',3,Q(1,3),99,99)])))

    def test_uncertainty(self):
        a=[('a','1',1,0,1,3)]; b=[('b','2',2,0,Q(1,2),Q(1,2))]
        r=interval_search(a,b,((-2,0),),max_terms=1)[0]
        self.assertTrue(r['compatible']); self.assertFalse(r['robust']); self.assertEqual(r['predictions'],((Q(1,4),Q(3,4)),))
        with self.assertRaises(ValueError): interval_search(a,[('a','2',2,0,0,1)])
