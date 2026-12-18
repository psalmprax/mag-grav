import unittest
import numpy as np
from fractions import Fraction as Q
from omega.r11 import *


class TestR11(unittest.TestCase):
    def test_vacuum(self):
        q=np.zeros((2,32)); d=constraints(q,q,.1,[0]*5)
        np.testing.assert_array_equal(d['mass'],0); np.testing.assert_array_equal(d['A'],1); np.testing.assert_array_equal(d['alpha'],1)
        u,v=step(q,q,.1,[0]*5,.01); np.testing.assert_array_equal(u,0); np.testing.assert_array_equal(v,0)

    def test_radial_wave(self):
        def profile(x): return x*np.maximum(0,1-x*x)**3
        errors=[]
        for n in (64,128,256):
            dr=2/n; r=(np.arange(n)+.5)*dr; amp=1e-5; t=.25; steps=n//2
            q=np.array([amp*profile(r)/r,np.zeros(n)]); p=np.zeros_like(q)
            for _ in range(steps): q,p=step(q,p,dr,[0]*5,t/steps)
            expected=amp*(profile(r-t)+profile(r+t))/(2*r)
            errors.append(np.sqrt(np.mean(((q[0]-expected)/amp)**2)))
        self.assertTrue(all(2.8<a/b<5.2 for a,b in zip(errors,errors[1:])),errors)

    def test_nonlinear_metric(self):
        n=100; dr=.02; r=(np.arange(n)+.5)*dr
        q=np.array([.01*np.maximum(0,1-r*r)**3,.02*np.maximum(0,1-r*r)**3]); p=np.zeros_like(q); c=[1,0,0,2,0]
        d=constraints(q,p,dr,c); initial=d['mass'][-1]; worst=0
        self.assertGreater(initial,0); self.assertLess(min(d['alpha']),1)
        for _ in range(100):
            q,p=step(q,p,dr,c,.002)
            d=constraints(q,p,dr,c); worst=max(worst,abs(d['mass'][-1]/initial-1))
        self.assertLess(worst,.02); self.assertLess(np.max(abs(d['mass_residual'])),1e-16); self.assertGreater(np.max(abs(p)),0)

    def test_domains(self):
        q=np.zeros((2,32))
        with self.assertRaises(ValueError): step(q,q,.1,[0]*5,.1)
        with self.assertRaises(ValueError): constraints(np.ones_like(q)*100,q,.1,[1]*5)

    def test_robust_equilibrium(self):
        t=((-2,1),(0,1),(0,2)); v=((Q(99999,100000),-4,3),(Q(100001,100000),-4,3))
        d=robust_equilibrium(t,v,(1,Q(1,2)),Q(1,1000),Q(1,5))
        self.assertTrue(d['curvature_certified']); self.assertTrue(d['interior_minimum_certified'])
        self.assertEqual(d['gradient_norm_upper'],Q(1,50000)); self.assertEqual(d['boundary_energy_lower'],Q(8,100000000))
        self.assertFalse(d['physical_success'])

    def test_uncertain_failure(self):
        t=((-2,1),(0,1),(0,2)); v=((Q(99,100),-4,3),(Q(101,100),-4,3))
        d=robust_equilibrium(t,v,(1,Q(1,2)),Q(1,1000),Q(1,5))
        self.assertFalse(d['interior_minimum_certified'])
        with self.assertRaises(ValueError): robust_equilibrium(t,v,(1,Q(1,2)),.001,Q(1,5))

    def test_mass_flux_refinement(self):
        errors=[]; drifts=[]
        for n in (50,100,200):
            dr=2/n; r=(np.arange(n)+.5)*dr
            q=np.array([.01*np.maximum(0,1-r*r)**3,.02*np.maximum(0,1-r*r)**3]); p=np.zeros_like(q); c=[1,0,0,2,0]
            initial=constraints(q,p,dr,c)['mass'][-1]
            for _ in range(n): q,p=step(q,p,dr,c,.2/n)
            d=constraints(q,p,dr,c); dt=1e-5; u,v=step(q,p,dr,c,dt); a=constraints(u,v,dr,c)
            A=(d['A'][1:]+d['A'][:-1])/2; speed=(d['speed'][1:]+d['speed'][:-1])/2
            flux=4*pi*d['edges'][1:-1]**2*A*speed*np.sum(d['derivative'][:,1:-1]*(p[:,1:]+p[:,:-1])/2,axis=0)
            rate=(a['mass'][1:-1]-d['mass'][1:-1])/dt
            errors.append(np.max(abs(rate-flux))); drifts.append(abs(d['mass'][-1]/initial-1))
        self.assertTrue(all(3<a/b<5 for a,b in zip(errors,errors[1:])),errors)
        self.assertTrue(all(3<a/b<5 for a,b in zip(drifts,drifts[1:])),drifts)
