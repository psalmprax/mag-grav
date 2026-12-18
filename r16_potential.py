"""Weak-field spherical Einstein–Klein–Gordon with a positive quartic potential.
G=c=1; same finite-domain assumptions as R1.5. No electromagnetic or modified
curvature coupling. Midpoint frozen coefficients, second-order spatial grid.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.fft import dst, idst
from r15_spherical import Grid
from r14_initial_data import Profile

@dataclass(frozen=True)
class PotentialGrid(Grid):
    mu: float=1.
    lam: float=0.
    def __post_init__(self):
        super().__post_init__()
        if not (math.isfinite(self.mu) and 0<=self.mu<=4 and math.isfinite(self.lam) and 0<=self.lam<=20):
            raise ValueError('require 0<=mu<=4 and 0<=lambda<=20')
    def potential(self,q):
        return .5*self.mu**2*q*q+.25*self.lam*q**4
    def derivative(self,q):
        return self.mu**2*q+self.lam*q**3
    def geometry(self,q,p):
        q,p,d=self.fields(q,p); r=self.r; h=self.h
        rf=(r[1:]+r[:-1])/2; qf=(q[1:]+q[:-1])/2
        W=(np.diff(q)/h)**2+((p[1:]+p[:-1])/2)**2
        k=4*np.pi*rf*W; z=k*h; J=np.r_[0.,np.cumsum(z)]
        if J[-1]>20: raise ValueError('outside supported integration range')
        # m' + k*m = k*r/2 + 4*pi*r^2*V. Stable also at k=0.
        exprel=np.divide(-np.expm1(-z),z,out=np.ones_like(z),where=z!=0)
        source=k*rf/2+4*np.pi*rf**2*self.potential(qf)
        m=np.r_[0.,np.cumsum(h*source*exprel*np.exp(J[1:]))]*np.exp(-J)
        C=np.divide(2*m,r,out=np.zeros_like(r),where=r>0)
        if not np.all(np.isfinite(C)) or np.max(C)>=.2: raise ValueError('outside supported compactness range (<0.2)')
        v=(1-C)*np.exp(J-J[-1]); a=1/np.sqrt(1-C); alpha=v*a
        return dict(m=m,C=C,v=v,a=a,alpha=alpha,phi_r=d)
    def rhs(self,q,p):
        q,p,_=self.fields(q,p)
        g=self.geometry(q,p); v=g['v']; r=self.r; h=self.h
        dq=v*p; vf=(v[1:]+v[:-1])/2; rf=(r[1:]+r[:-1])/2
        flux=rf**2*vf*np.diff(q)/h
        dp=np.zeros_like(p)
        dp[1:-1]=3*np.diff(flux)/(rf[1:]**3-rf[:-1]**3)
        dp[0]=6*vf[0]*(q[1]-q[0])/h**2
        dp-=g['alpha']*g['a']*self.derivative(q)
        dq[-1]=0.; dp[-1]=0.
        return dq,dp

def flat_reference(r, amplitude, mu, t):
    """Independent continuum-mode sine series for u=r*q, Dirichlet at 0,R.
    Finite sampled sine coefficients approximate the continuum projection.
    Used before the boundary can be reached; compare away from r=0.
    """
    r=np.asarray(r); R=r[-1]; u=r*Profile(amplitude).field(r)[0]
    k=np.arange(1,len(r)-1)*np.pi/R
    coeff=dst(u[1:-1],type=1,norm='ortho')
    ut=idst(coeff*np.cos(np.sqrt(k*k+mu*mu)*t),type=1,norm='ortho')
    return ut/r[1:-1]

def initial_reference(r, amplitude, mu, lam):
    """Independent continuum integrating-factor quadrature, time symmetric."""
    from scipy.special import betainc
    x=min(float(r),1.); a=amplitude
    J=lambda y: 2.4*np.pi*a*a*betainc(2,5,y*y)
    def f(y):
        q=a*(1-y*y)**3; d=-6*a*y*(1-y*y)**2
        return 2*np.pi*y*y*(d*d+mu*mu*q*q+.5*lam*q**4)*np.exp(J(y)-J(x))
    return quad(f,0,x,epsabs=1e-14,epsrel=1e-12)[0]

class Tests(unittest.TestCase):
    def test_vacuum(self):
        z=PotentialGrid(80,mu=2,lam=3).evolve(0,.3); np.testing.assert_array_equal(z['mass'],0); np.testing.assert_array_equal(z['geometry']['v'],1)
    def test_massless_limit(self):
        a=Grid(100).evolve(.04,.5); b=PotentialGrid(100,mu=0).evolve(.04,.5)
        np.testing.assert_allclose(a['q'],b['q'],atol=2e-15); np.testing.assert_allclose(a['mass'],b['mass'],atol=2e-15)
    def test_initial_quadratic(self):
        g=PotentialGrid(400,mu=2); q=Profile(.03).field(g.r)[0]; z=g.geometry(q,q*0)
        ref=Profile(.03,2).solve(g.r)['M']; np.testing.assert_allclose(z['m'],ref,atol=1e-6)
    def test_initial_quartic(self):
        g=PotentialGrid(400,mu=1,lam=20); q=Profile(.04).field(g.r)[0]; z=g.geometry(q,q*0)
        ref=[initial_reference(r,.04,1,20) for r in g.r[::20]]; np.testing.assert_allclose(z['m'][::20],ref,atol=1e-6)
    def test_weak_massive(self):
        g=PotentialGrid(600,mu=2); z=g.evolve(1e-5,.6); ref=flat_reference(g.r,1e-5,2,.6)
        self.assertLess(max(abs(z['q'][1:-1]-ref))/1e-5,.002)
    def test_potential_derivative(self):
        g=PotentialGrid(mu=2,lam=10); q=np.linspace(-.2,.2,9); h=1e-6
        np.testing.assert_allclose((g.potential(q+h)-g.potential(q-h))/(2*h),g.derivative(q),atol=1e-10)
    def test_zero_gradient_nonzero_potential(self):
        g=PotentialGrid(100,mu=1); q=np.full_like(g.r,.01); z=g.geometry(q,q*0)
        # Constant V, W=0, m=4*pi*V*r^3/3 (midpoint quadrature).
        self.assertAlmostEqual(z['m'][-1],4*np.pi*g.potential(.01)*g.radius**3/3,delta=4e-6)
        self.assertGreater(z['m'][1],0)
    def test_origin_source(self):
        g=PotentialGrid(100,mu=2,lam=10); q=np.full_like(g.r,.01); p=q*0; z=g.geometry(q,p); _,dp=g.rhs(q,p)
        self.assertAlmostEqual(dp[0],-z['alpha'][0]*z['a'][0]*g.derivative(q[0]),places=15)
    def test_exterior(self):
        g=PotentialGrid(200,mu=3,lam=10); z=g.evolve(.03,.4); mask=g.r>1.8; m=z['geometry']['m']; v=z['geometry']['v']; C=z['geometry']['C']
        np.testing.assert_allclose(m[mask],m[-1],atol=1e-13); np.testing.assert_allclose(v[mask],1-C[mask],atol=1e-13)
    def test_sign_symmetry(self):
        g=PotentialGrid(80,mu=2,lam=20); a=g.evolve(.04,.4); b=g.evolve(-.04,.4)
        np.testing.assert_array_equal(a['q'],-b['q']); np.testing.assert_array_equal(a['mass'],b['mass'])
    def test_mass_convergence(self):
        err=[]
        for n in (100,200,400):
            z=PotentialGrid(n,mu=2,lam=20).evolve(.04,.6); err.append(max(abs(z['mass']-z['mass'][0])))
        self.assertTrue(err[2]<err[1]/3<err[0]/9)
    def test_flux_convergence(self):
        a=PotentialGrid(100,mu=2,lam=20).evolve(.04,.6); b=PotentialGrid(200,mu=2,lam=20).evolve(.04,.6)
        self.assertLess(abs(b['flux_residual']),abs(a['flux_residual'])/2)
    def test_spatial_convergence(self):
        a,b,c=[PotentialGrid(n,mu=2,lam=20).evolve(.04,.6)['q'] for n in (100,200,400)]
        self.assertGreater(max(abs(a-b[::2]))/max(abs(b-c[::2])),3)
    def test_temporal_convergence(self):
        g=PotentialGrid(100,mu=2,lam=20); a,b,c=[g.evolve(.04,.4,cfl)['q'] for cfl in (.3,.15,.075)]
        self.assertGreater(max(abs(a-b))/max(abs(b-c)),8)
    def test_radial_constraints(self):
        errors=[]
        for n in (200,400,800):
            g=PotentialGrid(n,mu=2,lam=20); z=g.evolve(.04,.3); a=z['geometry']; r=g.r; C=a['C']; W=a['phi_r']**2+z['p']**2; V=g.potential(z['q']); mask=(r>.1)&(r<1.6)
            em=max(abs(np.gradient(a['m'],g.h)[mask]-(2*np.pi*r*r*(1-C)*W+4*np.pi*r*r*V)[mask]))
            ev=max(abs(np.gradient(np.log(a['v']),g.h)[mask]-(C[mask]/r[mask]-8*np.pi*r[mask]*V[mask])/(1-C[mask])))
            errors.append(np.array([em,ev]))
        self.assertTrue(np.all(errors[-1]<errors[-2]/3)); self.assertTrue(np.all(errors[-1]<1e-5))
    def test_quartic_effect(self):
        a=PotentialGrid(100,mu=1,lam=0).evolve(.06,.5); b=PotentialGrid(100,mu=1,lam=20).evolve(.06,.5)
        self.assertGreater(max(abs(a['q']-b['q'])),1e-6); self.assertGreater(b['mass'][0],a['mass'][0])
    def test_invalid_parameters(self):
        for mu,lam in [(-1,0),(5,0),(0,-1),(0,21),(float('nan'),0),(0,float('inf'))]:
            with self.assertRaises(ValueError): PotentialGrid(mu=mu,lam=lam)
    def test_strong_field_rejected(self):
        g=PotentialGrid(100,mu=4,lam=20); q=Profile(1).field(g.r)[0]
        with self.assertRaises(ValueError): g.geometry(q,q*0)
    def test_mass_monotonic(self):
        z=PotentialGrid(200,mu=2,lam=20).evolve(.04,.5); self.assertGreaterEqual(min(np.diff(z['geometry']['m'])),-1e-14)
    def test_list_rhs(self):
        g=PotentialGrid(80); q=np.zeros(81); a,b=g.rhs(q.tolist(),q.tolist()); np.testing.assert_array_equal(a,0); np.testing.assert_array_equal(b,0)
