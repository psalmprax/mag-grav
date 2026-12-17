import unittest
from fractions import Fraction as Q
import numpy as np
from omega.r9 import *


class TestR9(unittest.TestCase):
    def test_wave_mode(self):
        n=64; dx=2*np.pi/n; x=np.arange(n)*dx
        q=np.array([np.sin(x),np.zeros(n)]); p=np.zeros_like(q); c=[0]*5
        w=2*np.sin(dx/2)/dx; errors=[]
        for steps in (64,128,256):
            u,v=q,p
            for _ in range(steps): u,v=wave_step(u,v,c,dx,1/steps)
            errors.append(np.max(abs(u[0]-np.sin(x)*np.cos(w))))
        self.assertTrue(all(3.9<a/b<4.1 for a,b in zip(errors,errors[1:])),errors)
    def test_nonlinear_energy(self):
        x=np.arange(64)*2*np.pi/64; dx=2*np.pi/64
        q=np.array([.2*np.sin(x),.3*np.cos(x)]); p=np.zeros_like(q); c=[1,0,0,2,0]
        e=energy(q,p,c,dx); worst=0
        for _ in range(1000):
            q,p=wave_step(q,p,c,dx,.002); worst=max(worst,abs(energy(q,p,c,dx)-e)/e)
        self.assertLess(worst,1e-5)
    def test_stress(self):
        q=np.ones((2,8)); p=np.zeros_like(q); t=stress(q,p,[1,0,0,2,0],.1)
        np.testing.assert_allclose(t[:,0,0],3); np.testing.assert_allclose(t[:,1,1],-3)
        np.testing.assert_allclose(t[:,0,1],0)
        p[0]=1; q[0]=np.sin(np.arange(8)*2*np.pi/8)
        t=stress(q,p,[1,0,0,2,0],.1)
        self.assertTrue(np.all(t[:,0,0]>=abs(t[:,0,1])))
        np.testing.assert_allclose(t,t.transpose(0,2,1))
    def test_massless_flrw(self):
        a=flrw([0,0],[1,0],[0]*5,1,2)
        h=1/np.sqrt(6); t=a['time']
        np.testing.assert_allclose(a['H'],h/(1+3*h*t),rtol=1e-8)
        np.testing.assert_allclose(a['log_a'],np.log1p(3*h*t)/3,atol=1e-9)
        self.assertTrue(np.all(a['accel_over_a']<0))
    def test_coupled_flrw(self):
        a=flrw([.2,.3],[0,0],[1,0,0,2,0],1,3)
        self.assertLess(np.max(abs(a['constraint'])),1e-9)
        self.assertTrue(np.all(np.diff(a['density'])<=1e-10))
        self.assertGreater(a['log_a'][-1],0)
        self.assertNotEqual(a['field'][0,-1],.2)
    def test_robust_curvature(self):
        t=((-2,1),(0,1),(0,2)); v=((Q(99,100),-4,3),(Q(101,100),-4,3))
        a=robust_curvature(t,v,(Q(999,1000),Q(1001,1000)),(Q(499,1000),Q(501,1000)))
        self.assertTrue(a['uniform_positive']); self.assertGreater(a['determinant_lower'],0)
        self.assertFalse(robust_curvature(t,((0,-4,3),v[1]),(Q(999,1000),Q(1001,1000)),(Q(499,1000),Q(501,1000)))['uniform_positive'])
    def test_invalid(self):
        q=np.zeros((2,8))
        with self.assertRaises(ValueError): wave_step(q,q,[0]*5,.1,.1)
        with self.assertRaises(ValueError): wave_step(q,q,[-1,0,0,0,0],.1,.01)
        with self.assertRaises(ValueError): flrw([0,0],[0,0],[0]*5,-1,1)
        with self.assertRaises(ValueError): robust_curvature(((-2,1),),((.1,),),(1,2),(0,1))
    def test_local_balance(self):
        rng=np.random.default_rng(42); q,p=rng.normal(size=(2,64)),rng.normal(size=(2,64))
        np.testing.assert_allclose(semidiscrete_balance(q,p,[1,2,3,4,5],.1),0,atol=2e-12)
    def test_discovery_to_evolution(self):
        def d(lab,i,p,q): return (lab,str(i),p,q,-2*p-4*p*q*q,-4*p*p*q)
        a=[d('a',i,p,q) for i,(p,q) in enumerate(((1,1),(2,1),(1,2),(2,3)))]; b=[d('b',0,3,2)]
        c=recovered_coefficients(a,b); self.assertEqual(c,(1,0,0,2,0))
        q=np.full((2,8),.2); p=np.zeros_like(q); u,v=wave_step(q,p,c,.1,.01)
        self.assertLess(u[0,0],q[0,0]); self.assertLess(v[1,0],0)
        self.assertGreater(flrw([.2,.2],[0,0],c,1,1)['log_a'][-1],0)
        with self.assertRaises(ValueError): recovered_coefficients(a,[('b','0',3,2,99,99)])
