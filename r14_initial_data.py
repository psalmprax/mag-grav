"""Localized spherical, time-symmetric Einstein–scalar initial data (G=c=1).
Dimensionless x=r/R, M=m/R, mu=scalar inverse length * R. K_ij=0 and
normal scalar momentum=0. Compact C2 polynomial scalar profile. This is
initial data, not a static solution or a dynamical Einstein-matter solver.
"""
from dataclasses import dataclass
from fractions import Fraction
import math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import betainc
import sympy as s
import unittest

@dataclass(frozen=True)
class Profile:
    amplitude: float=.05
    mu: float=0.
    def __post_init__(self):
        if not math.isfinite(self.amplitude) or not math.isfinite(self.mu) or self.mu<0:
            raise ValueError('finite amplitude and nonnegative dimensionless mass required')
    def compactness_upper(self):
        # q_x^2 <= 36 a^2 x^2, q^2 <= a^2. Replace pi by 22/7.
        # Bound 2M/x by integrating the flat-space source, including outside.
        a,mu=Fraction(float(self.amplitude)),Fraction(float(self.mu))
        return Fraction(22,7)*a*a*(Fraction(144,5)+Fraction(4,3)*mu*mu)
    def require_regular(self):
        if self.compactness_upper()>=1:
            raise ValueError('sufficient global subcritical compactness bound not certified')
    def field(self,x):
        x=np.asarray(x,float)
        if not np.all(np.isfinite(x)) or np.any(x<0): raise ValueError('finite nonnegative radius required')
        z=np.minimum(x,1.)
        return self.amplitude*(1-z*z)**3, -6*self.amplitude*z*(1-z*z)**2
    def source(self,x):
        q,dq=self.field(x)
        return 2*np.pi*x*x*(dq*dq+(self.mu*q)**2),4*np.pi*x*dq*dq
    def flat_mass(self):
        return quad(lambda x:float(self.source(x)[0]),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    def reference(self,x):
        # Integrating factor independent of ODE integration; J'=4 pi x q_x².
        if not math.isfinite(x) or x<0: raise ValueError('invalid radius')
        self.require_regular(); x=min(x,1.)
        J=lambda t: 2.4*np.pi*self.amplitude**2*betainc(2,5,t*t)
        # Normalize the integral to avoid cancellation/absolute tolerance loss near zero.
        def integrand(y):
            z=x*y; w=1-z*z
            return y*y*(36*(self.amplitude*z)**2*w**4+(self.amplitude*self.mu)**2*w**6)*np.exp(J(z)-J(x))
        return 2*np.pi*x**3*quad(integrand,0,1,epsabs=1e-15,epsrel=1e-13)[0]
    def solve(self,radii,rtol=1e-10):
        self.require_regular()
        x=np.asarray(radii,float)
        if x.ndim!=1 or not len(x) or not np.all(np.isfinite(x)) or np.any(x<0) or not 0<rtol<1: raise ValueError('invalid radii/tolerance')
        def rhs(t,y):
            b,k=self.source(t)
            return [b-k*y[0]]
        sol=solve_ivp(rhs,(0,1),[0.],dense_output=True,method='DOP853',rtol=rtol,atol=rtol*1e-4)
        if not sol.success: raise RuntimeError(sol.message)
        M=sol.sol(np.minimum(x,1.))[0]
        # The dense interpolant loses relative accuracy as the mass tends to zero.
        near=x<.02
        M[near]=[self.reference(float(t)) for t in x[near]]
        C=np.divide(2*M,x,out=np.zeros_like(M),where=x>0)
        q,dq=self.field(x)
        rho=.5*((1-C)*dq*dq+(self.mu*q)**2) # R² rho_phys
        if not np.all(np.isfinite([M,C,rho])) or np.any(C>=1) or np.any(M<0): raise RuntimeError('invalid numerical output')
        return dict(x=x,M=M,compactness=C,radial_metric=1/(1-C),rho_scaled=rho,adm_mass_scaled=float(sol.y[0,-1]),compactness_upper=float(self.compactness_upper()))

def symbolic_constraint():
    # Ultrastatic product curvature equals the slice's intrinsic scalar curvature.
    # Independent existing tensor implementation, away from origin/coordinate poles.
    from r09_covariant import geometry
    t,r,th,p=s.symbols('t r theta phi',positive=True)
    M=s.Function('M')(r)
    g=s.diag(-1,1/(1-2*M/r),r*r,r*r*s.sin(th)**2)
    return s.simplify(geometry(g,(t,r,th,p))['scalar']-4*s.diff(M,r)/r**2)

class Tests(unittest.TestCase):
    def test_vacuum(self):
        q=Profile(0).solve([0,.5,1,3]); np.testing.assert_array_equal(q['M'],0); np.testing.assert_array_equal(q['radial_metric'],1)
    def test_constraint_geometry(self): self.assertEqual(symbolic_constraint(),0)
    def test_reference(self):
        p=Profile(.05,.7); x=np.linspace(0,2,31); q=p.solve(x); np.testing.assert_allclose(q['M'],[p.reference(t) for t in x],atol=2e-12,rtol=1e-8)
    def test_exterior(self):
        q=Profile().solve([1,2,4]); np.testing.assert_allclose(q['M'],q['adm_mass_scaled']); np.testing.assert_array_equal(q['rho_scaled'],0); self.assertAlmostEqual(q['compactness'][0]/4,q['compactness'][-1])
    def test_origin(self):
        q=Profile(.05,.7).solve([0]); self.assertEqual(q['M'][0],0); self.assertEqual(q['radial_metric'][0],1); self.assertAlmostEqual(q['rho_scaled'][0],.5*.05**2*.7**2)
    def test_bound(self):
        p=Profile(.07,.9); q=p.solve(np.linspace(0,3,200)); self.assertGreater(q['compactness_upper'],max(q['compactness'])); self.assertLess(q['compactness_upper'],1)
    def test_mass_positive(self):
        p=Profile(.06,.9); q=p.solve(np.linspace(0,1,101)); self.assertGreater(q['adm_mass_scaled'],0); self.assertLess(q['adm_mass_scaled'],p.flat_mass()); self.assertTrue(np.all(np.diff(q['M'])>=-1e-12))
    def test_amplitude_sign(self): np.testing.assert_array_equal(Profile(.03).solve([.5,1])['M'],Profile(-.03).solve([.5,1])['M'])
    def test_weak_field(self):
        p=Profile(.0001,.5); self.assertAlmostEqual(p.solve([1])['adm_mass_scaled']/p.flat_mass(),1,places=7)
    def test_refine(self):
        p=Profile(.07,1); x=np.linspace(.05,1,31); ref=np.array([p.reference(t) for t in x]); a=p.solve(x,1e-5)['M']; b=p.solve(x,1e-10)['M']; self.assertLess(max(abs(b-ref)),max(abs(a-ref))/10)
    def test_mass_scaling(self):
        a=Profile(.04,0).solve([1])['adm_mass_scaled']; b=Profile(.04,1).solve([1])['adm_mass_scaled']; self.assertGreater(b,a)
    def test_reject_uncertified(self):
        with self.assertRaises(ValueError): Profile(.2).solve([1])
    def test_bad_arguments(self):
        for p in (float('nan'),float('inf')):
            with self.assertRaises(ValueError): Profile(p)
        with self.assertRaises(ValueError): Profile(mu=-1)
        for x in ([],[-1],[float('nan')],[[1]]):
            with self.assertRaises(ValueError): Profile().solve(x)
    def test_order(self):
        q=Profile().solve([2,0,.4,.4]); self.assertEqual(q['M'][1],0); self.assertEqual(q['M'][2],q['M'][3]); self.assertGreater(q['M'][0],q['M'][2])

    def test_near_origin(self):
        x=10.**np.arange(-16.,-2.)
        for mu in (0.,.5):
            p=Profile(.05,mu); q=p.solve(x); self.assertTrue(np.all(q['M']>0))
            power=5 if mu==0 else 3
            coeff=2*np.pi*.05**2*(36/5 if mu==0 else mu**2/3)
            np.testing.assert_allclose(q['M'][:9]/x[:9]**power,coeff,rtol=1e-10)

    def test_large_mu_small_amplitude(self):
        p=Profile(1e-200,1e199); q=p.solve([0,.5,1]); self.assertAlmostEqual(q['rho_scaled'][0],.005); self.assertGreater(q['adm_mass_scaled'],0); self.assertAlmostEqual(q['adm_mass_scaled'],p.reference(1),places=11)
