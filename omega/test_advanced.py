import unittest
from fractions import Fraction as F
from math import exp, log, cosh, sinh
import numpy as np
from omega.advanced import *


class TestAdvanced(unittest.TestCase):
    def test_sphere_closed_form(self):
        for x in (.01,.2,2,20):
            a=log_yukawa_ratio(x,.1,1)
            expected=3*(x*cosh(x)-sinh(x))/x**3*(1+x+.1)*exp(-x-.1)
            self.assertAlmostEqual(exp(a),expected,places=9)

    def test_range_limits(self):
        self.assertAlmostEqual(log_yukawa_ratio(1,0,1e8),0,places=12)
        self.assertAlmostEqual(exp(log_yukawa_ratio(1e8,0,1))*1e8,1.5,places=6)
        self.assertGreater(yukawa_requirement(1,1000),1000)

    def test_deformation(self):
        r=EARTH_R+1
        actual=EARTH_MU*((r-1)**-2+(r+1)**-2)/2-EARTH_MU/r**2
        self.assertLessEqual(abs(actual),deformation_bound(1,1))
        with self.assertRaises(ValueError): deformation_bound(1,0)

    def test_exact_discovery(self):
        a=[Datum('a',str(r),r,F(4,r*r),F(4,r*r)) for r in (1,2)]
        b=[Datum('b','3',3,F(4,9),F(4,9))]
        self.assertEqual([x[0] for x in exact_laws(a,b) if x[4]],[2])
        self.assertFalse(any(x[3] for x in exact_laws(a,[Datum('b','3',3,1,1)])))
        with self.assertRaises(ValueError): exact_laws(a,[Datum('a','3',3,1,1)])

    def test_compatible_not_robust(self):
        a=[Datum('a','1',1,3,5),Datum('a','2',2,F(3,4),F(5,4))]
        b=[Datum('b','3',3,F(4,9),F(4,9))]
        x=exact_laws(a,b)[1]; self.assertTrue(x[3]); self.assertFalse(x[4])

    def test_thermal_closed(self):
        t,heat,r=thermal_network([310,290],[2,2],[[0,1],[1,0]],300,[0,0],[0,0],2)
        np.testing.assert_allclose(t,[300+10*exp(-2),300-10*exp(-2)])
        self.assertEqual(heat,0); self.assertAlmostEqual(r,0)

    def test_thermal_cooling(self):
        t,heat,r=thermal_network([300],[10],[[0]],300,[2],[10],5)
        self.assertAlmostEqual(t[0],305-5*exp(-1)); self.assertAlmostEqual(heat,50-10*(t[0]-300)); self.assertAlmostEqual(r,0)

    def test_nonlinear_energy(self):
        q,v=.1,0.; initial=2*q*q/2+10*q**4/4; heat=0
        for _ in range(200): q,v,_,h=nonlinear_step(q,v,.01,1,.1,2,10,0); heat+=h
        self.assertAlmostEqual(v*v/2+q*q+2.5*q**4+heat,initial,places=11)

    def test_nonlinear_linear_limit(self):
        q,v=.1,.2; dt=.01; x,w,_,_=nonlinear_step(q,v,dt,1,.1,2,0,1)
        vm=(2*v/dt+1-2*q)/(2/dt+.1+dt)
        self.assertAlmostEqual(x,q+dt*vm); self.assertAlmostEqual(w,2*vm-v)

    def test_gate(self):
        a=gate({}); self.assertEqual(len(a['missing']),8)
        b={k:True for k in a['missing']}; self.assertFalse(gate(b)['eligible_for_independent_review']); self.assertTrue(gate(b,synthetic=False)['eligible_for_independent_review']); self.assertFalse(gate(b,synthetic=False)['physical_success'])
        with self.assertRaises(ValueError): gate({'complete_boundary':1})

    def test_bad_domains(self):
        with self.assertRaises(ValueError): Datum('a','b',1.0,0,1)
        with self.assertRaises(ValueError): thermal_network([300],[1],[[1]],300,[0],[0],1)
        with self.assertRaises(ValueError): nonlinear_step(0,0,.1,1,0,1,-1,0)
        with self.assertRaises(ValueError): log_yukawa_ratio(1,0,0)
