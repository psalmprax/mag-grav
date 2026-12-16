"""Exact spherically symmetric massless scalar propagation on fixed flat spacetime.
Dimensionless radius and time (initial support radius=1, c=1); zero initial velocity.
Separate benchmark from self-gravitating initial data. No claim of coupled evolution.
"""
import math
from scipy.integrate import quad
import numpy as np
import unittest


def state(t,r,amplitude=1.):
    if not all(math.isfinite(x) for x in (t,r,amplitude)) or min(t,r)<0:
        raise ValueError('finite nonnegative time/radius and finite amplitude required')
    if r+t<=1:
        # Expand the odd compact polynomial in even powers of t; avoids division
        # by radius and cancellation when both characteristics are inside.
        q=dt=dr=0.
        for n,c in [(1,1),(3,-3),(5,3),(7,-1)]:
            for j in range(0,n,2):
                k=n-j-1; a=amplitude*c*math.comb(n,j)
                q+=a*r**k*t**j
                if j: dt+=a*j*r**k*t**(j-1)
                if k: dr+=a*k*r**(k-1)*t**j
        return q,dt,dr
    def f(z):
        if abs(z)>=1: return 0.,0.
        w=(1-abs(z))*(1+abs(z))
        return amplitude*z*w**3, amplitude*w*w*(1-7*z*z)
    if r==0: return 0.,0.,0.
    a,da=f(r-t); b,db=f(r+t)
    u=(a+b)/2; q=u/r
    return q,(db-da)/(2*r),((da+db)/2-q)/r


def energy(t,amplitude=1.,radius=None):
    if not math.isfinite(t) or t<0 or not math.isfinite(amplitude): raise ValueError('invalid time/amplitude')
    end=t+1 if radius is None else radius
    if not math.isfinite(end) or end<0: raise ValueError('invalid radius')
    end=min(end,t+1)
    if end==0: return 0.
    def density(r):
        _,dt,dr=state(t,r,amplitude); return 2*np.pi*r*r*(dt*dt+dr*dr)
    points=[p for p in (abs(1-t),) if 0<p<end]
    return quad(density,0,end,points=points,epsabs=1e-12,epsrel=1e-11)[0]


def outward_power(t,r,amplitude=1.):
    _,dt,dr=state(t,r,amplitude)
    return -4*np.pi*r*r*dt*dr

class Tests(unittest.TestCase):
    def test_initial(self):
        from r14_initial_data import Profile
        for r in np.linspace(0,2,21):
            p,dp=Profile(.05).field(r); q,dt,dr=state(0,r,.05)
            np.testing.assert_allclose([q,dt,dr],[p,0,dp],atol=1e-15)
    def test_support(self):
        for t in (0,.5,1,2,10): self.assertEqual(state(t,t+1.1),(0.,0.,0.))
    def test_inner_empty(self): self.assertEqual(state(3,1),(0.,0.,0.))
    def test_center(self):
        for t in (.1,.5,.9):
            q,dt,dr=state(t,0); self.assertAlmostEqual(q,(1-t*t)**2*(1-7*t*t)); self.assertEqual(dr,0)
            np.testing.assert_allclose(state(t,1e-12)[:2],[q,dt],atol=1e-12)
    def test_center_after_pulse(self): self.assertEqual(state(2,0),(0.,0.,0.))
    def test_energy(self):
        e=energy(0); self.assertGreater(e,0)
        for t in (.3,.9,1,1.1,2,5,20): self.assertAlmostEqual(energy(t),e,places=10)
    def test_independent_energy(self):
        from r14_initial_data import Profile
        self.assertAlmostEqual(energy(0,.05),Profile(.05).flat_mass(),places=12)
    def test_flux(self):
        # Integrated conservation in a fixed ball; independent time quadrature.
        for R,t0,t1 in ((.8,.1,.6),(1.2,.3,1.4),(2.,1.,3.)):
            flux=quad(lambda t:outward_power(t,R),t0,t1,points=[p for p in (abs(1-R),1+R) if t0<p<t1],epsabs=1e-11)[0]
            self.assertAlmostEqual(energy(t1,radius=R)-energy(t0,radius=R)+flux,0,places=9)
    def test_wave_equation(self):
        h=1e-5
        for t,r in ((.2,.3),(.8,.5),(1.2,.8)):
            q,_,dr=state(t,r)
            tt=(state(t+h,r)[1]-state(t-h,r)[1])/(2*h)
            rr=(state(t,r+h)[2]-state(t,r-h)[2])/(2*h)
            self.assertAlmostEqual(tt,rr+2*dr/r,places=6)
    def test_invalid(self):
        for t,r in ((-1,0),(0,-1),(float('nan'),1)):
            with self.assertRaises(ValueError): state(t,r)
        with self.assertRaises(ValueError): energy(0,radius=-1)
    def test_zero(self): self.assertEqual(energy(2,0),0)
    def test_late_outgoing(self):
        t=3.; r=3.5
        q,dt,dr=state(t,r); self.assertAlmostEqual(dt+dr+q/r,0)
