import unittest
import numpy as np
from omega.r10 import *


class TestR10(unittest.TestCase):
    def test_wave_mode(self):
        n=8; dx=2*np.pi/n; x=np.arange(n)*dx
        q=np.array([np.sin(x[:,None,None]+x[None,:,None]+x[None,None,:]),np.zeros((n,n,n))]); p=np.zeros_like(q)
        w=np.sqrt(12)*np.sin(dx/2)/dx; errors=[]
        for k in (16,32,64):
            u,v=q,p
            for _ in range(k): u,v=step(u,v,[0]*5,dx,1/k)
            errors.append(np.max(abs(u[0]-q[0]*np.cos(w))))
        self.assertTrue(all(3.9<a/b<4.1 for a,b in zip(errors,errors[1:])),errors)

    def test_nonlinear_energy(self):
        x=np.arange(12)*2*np.pi/12; dx=2*np.pi/12
        q=np.array([.2*np.sin(x[:,None,None]+x[None,:,None]+x[None,None,:]),.3*np.cos(x[:,None,None]-x[None,:,None]+x[None,None,:])]); p=np.zeros_like(q); c=[1,0,0,2,0]
        e=energy(q,p,c,dx); worst=0
        for _ in range(200):
            q,p=step(q,p,c,dx,.005); worst=max(worst,abs(energy(q,p,c,dx)/e-1))
        self.assertLess(worst,1e-4)

    def test_stress(self):
        rng=np.random.default_rng(42); q,p=rng.normal(size=(2,4,4,4)),rng.normal(size=(2,4,4,4))
        T=stress(q,p,[1,0,0,2,0],.1)
        np.testing.assert_allclose(T,T.swapaxes(-1,-2))
        self.assertTrue(np.all(T[...,0,0]>=np.linalg.norm(T[...,0,1:],axis=-1)))
        for n in np.eye(3):
            for sign in (-1,1):
                k=np.r_[1.,sign*n]; self.assertTrue(np.all(np.einsum('i,...ij,j->...',k,T,k)>=-1e-12))
        T=stress(np.ones((2,4,4,4)),np.zeros((2,4,4,4)),[1,0,0,2,0],.1)
        np.testing.assert_allclose(T,np.broadcast_to(np.diag([3.,-3.,-3.,-3.]),T.shape))

    def test_spherical_vacuum(self):
        d=spherical_initial([0,0],1,[1,0,0,2,0]); self.assertEqual(d['exterior_mass'],0)
        np.testing.assert_array_equal(d['metric_A'],1)

    def test_spherical_constraint(self):
        a=spherical_initial([.01,.02],1,[1,0,0,2,0]); b=spherical_initial([.01,.02],1,[1,0,0,2,0],1e-12)
        self.assertGreater(a['exterior_mass'],0); self.assertTrue(np.all(np.diff(a['mass'])>=0))
        self.assertLess(np.max(1-a['metric_A']),a['compactness_upper'])
        self.assertLess(abs(a['mass_residual']),1e-10)
        self.assertAlmostEqual(a['exterior_mass'],b['exterior_mass'],places=10)

    def test_weak_field_limit(self):
        a=.00001; r=1.; d=spherical_initial([a,0],r,[0]*5)
        flat=quad(lambda x:4*pi*x*x*(4*a*x*(1-x*x))**2/2,0,r)[0]
        self.assertLess(d['exterior_mass'],flat); self.assertAlmostEqual(d['exterior_mass']/flat,1,places=7)

    def test_energy_scale(self):
        d=energy_source_control(1e6,1)
        self.assertAlmostEqual(d['added_mass_kg']*C*C,1e6)
        self.assertAlmostEqual(d['fraction']*d['energy_for_equal_attraction_J']/1e6,1)
        self.assertGreater(d['attractive_acceleration'],0); self.assertFalse(d['physical_success'])

    def test_domains(self):
        q=np.zeros((2,4,4,4))
        with self.assertRaises(ValueError): step(q,q,[0]*5,.1,.1)
        with self.assertRaises(ValueError): spherical_initial([1,1],1,[1]*5)
        with self.assertRaises(ValueError): spherical_initial([0,0],0,[0]*5)
        with self.assertRaises(ValueError): energy_source_control(1,0)

    def test_complete_boundary(self):
        a=force_ledger([2,3],[[0,0,0],[1,0,0]],10,[0,0,2])
        np.testing.assert_allclose(a['internal_forces'],[[6*G,0,0],[-6*G,0,0]],rtol=1e-14)
        np.testing.assert_allclose(a['internal_residual'],0,atol=1e-25)
        np.testing.assert_allclose(a['external_reaction'],-5*a['com_acceleration'],rtol=1e-14)
        self.assertGreater(a['com_acceleration'][2],0)
        with self.assertRaises(ValueError): force_ledger([1,1],[[0,0,0],[0,0,0]],10,[0,0,2])
