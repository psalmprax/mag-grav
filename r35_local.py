"""Local two-field toy Hamiltonian on a periodic 1D line, in normalized units.
Not a covariant material action or a calibrated gravitational model. Spatial
continuum characteristic speeds are 1 and cmat; the finite lattice has no
strict light cone. The periodic box is not a finite vehicle.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import solve_ivp

C=299792458.0

@dataclass(frozen=True)
class Model:
    n:int=128
    L:float=12.
    m2:float=1.
    lam:float=1.
    K:float=4.
    J:float=1.
    g:float=2.
    q0:float=0.
    cmat:float=.35
    def __post_init__(self):
        if type(self.n) is not int or not 16<=self.n<=1024: raise ValueError('grid')
        vals=(self.L,self.m2,self.lam,self.K,self.J,self.g,self.q0,self.cmat)
        if not all(math.isfinite(z) for z in vals) or not (1<=self.L<=100 and 0<=self.m2<=20 and 0<self.lam<=20 and .05<=self.K<=100 and .05<=self.J<=100 and 0<=self.g<=20 and abs(self.q0)<=3 and 0<self.cmat<=1): raise ValueError('parameter domain')
        if self.effective_quartic<=1e-8: raise ValueError('coercivity not certified')
    @property
    def h(self): return self.L/self.n
    @property
    def x(self): return (np.arange(self.n)-self.n//2)*self.h
    @property
    def effective_quartic(self): return self.lam-self.g**2/(2*self.K)
    def equilibrium(self):
        a=self.m2-self.g*self.q0
        phi=math.sqrt(max(0.,-a/self.effective_quartic))
        return phi,self.q0+self.g*phi**2/(2*self.K)
    def lap(self,z): return (np.roll(z,-1)+np.roll(z,1)-2*z)/self.h**2
    def grad_bond(self,z): return (np.roll(z,-1)-z)/self.h
    def accel(self,p,q):
        return self.lap(p)-(self.m2-self.g*q)*p-self.lam*p**3, self.cmat**2*self.lap(q)+(-self.K*(q-self.q0)+self.g*p*p/2)/self.J
    def densities(self,p,v,q,w):
        dp=self.grad_bond(p); dq=self.grad_bond(q)
        ep=.5*v*v+.25*(dp*dp+np.roll(dp*dp,1))+.5*(self.m2-self.g*q)*p*p+.25*self.lam*p**4
        eq=.5*self.J*w*w+.25*self.J*self.cmat**2*(dq*dq+np.roll(dq*dq,1))+.5*self.K*(q-self.q0)**2
        return ep,eq
    def fluxes(self,p,v,q,w):
        return -.5*(v+np.roll(v,-1))*self.grad_bond(p), -.5*self.J*self.cmat**2*(w+np.roll(w,-1))*self.grad_bond(q)
    def divergence(self,f): return (f-np.roll(f,1))/self.h
    def initial(self,amplitude=.8,seed=.02,width=.65):
        if not all(math.isfinite(z) for z in (amplitude,seed,width)) or not (0<=amplitude<=3 and 0<=seed<=.2 and .1<=width<=self.L/4): raise ValueError('initial controls')
        # Smooth compact support, zero outside width; no periodic seam.
        z=self.x/width; bump=np.zeros_like(z); mask=np.abs(z)<1
        bump[mask]=np.exp(1-1/(1-z[mask]**2))
        return np.array([seed*bump,np.zeros(self.n),self.q0+amplitude*bump,np.zeros(self.n)])
    def evolve(self,initial,tmax=5.,rtol=1e-9,samples=101):
        initial=np.asarray(initial,dtype=float)
        if initial.shape!=(4,self.n) or not np.isfinite(initial).all() or np.max(abs(initial))>10: raise ValueError('initial state')
        if not math.isfinite(tmax) or not math.isfinite(rtol) or not (0<tmax<=30 and 1e-12<=rtol<=1e-5) or type(samples) is not int or not 2<=samples<=501: raise ValueError('integration controls')
        def rhs(t,y):
            p,v,q,w,*_=y.reshape(7,self.n); ap,aq=self.accel(p,q); fp,fq=self.fluxes(p,v,q,w)
            return np.array([v,ap,w,aq,fp,fq,self.g*p*p*w/2]).ravel()
        sol=solve_ivp(rhs,(0,tmax),np.r_[initial.ravel(),np.zeros(3*self.n)],method='DOP853',rtol=rtol,atol=rtol*.01,max_step=self.h/2,t_eval=np.linspace(0,tmax,samples))
        if not sol.success or not np.isfinite(sol.y).all(): raise RuntimeError('integration failed')
        ep0,eq0=self.densities(*initial); E0=self.h*np.sum(ep0+eq0); maxE=maxP=maxQ=maxW=0.; records=[]
        for t,y in zip(sol.t,sol.y.T):
            p,v,q,w,Ip,Iq,W=y.reshape(7,self.n); ep,eq=self.densities(p,v,q,w)
            rp=ep-ep0+self.divergence(Ip)+W; rq=eq-eq0+self.divergence(Iq)-W
            E=self.h*np.sum(ep+eq); maxE=max(maxE,abs(E-E0)); maxP=max(maxP,np.max(abs(rp))); maxQ=max(maxQ,np.max(abs(rq))); maxW=max(maxW,abs(self.h*np.sum(eq-eq0-W)))
            records.append(dict(t=float(t),scalar_energy=float(self.h*np.sum(ep)),material_energy=float(self.h*np.sum(eq)),max_phi=float(np.max(abs(p))),max_q=float(np.max(q)),work_to_material=float(self.h*np.sum(W))))
        return dict(initial_energy=float(E0),max_total_energy_error=float(maxE),max_local_scalar_residual=float(maxP),max_local_material_residual=float(maxQ),max_integrated_work_error=float(maxW),records=records,final_state=sol.y[:4*self.n,-1].reshape(4,self.n))

def probe_acceleration(gradient, beta, field_scale, length_m):
    """Conditional test-body conformal force: A=exp(beta*field_scale*phi).
    Nonrelativistic, weak physical metric, stationary test body; no self-force.
    beta*field_scale dimensionless; gradient is dphi/d(normalized x).
    """
    if not all(math.isfinite(z) for z in (gradient,beta,field_scale,length_m)) or length_m<=0 or field_scale<=0: raise ValueError('probe domain')
    a=-C*C*beta*field_scale*gradient/length_m
    if not math.isfinite(a): raise ValueError('overflow')
    return a

class LocalTests(unittest.TestCase):
    def test_bad_grid(self):
        with self.assertRaises(ValueError): Model(n=4)
    def test_speed(self):
        with self.assertRaises(ValueError): Model(cmat=1.1)
    def test_coercivity(self):
        with self.assertRaises(ValueError): Model(g=4)
    def test_equilibrium(self):
        m=Model(q0=.8); p,q=m.equilibrium(); a,b=m.accel(np.full(m.n,p),np.full(m.n,q)); self.assertLess(max(abs(a)),1e-12); self.assertLess(max(abs(b)),1e-12)
    def test_zero_branch(self): self.assertEqual(Model().equilibrium(),(0.,0.))
    def test_local_identity(self):
        m=Model(n=32); rng=np.random.default_rng(42); p,v,q,w=rng.normal(size=(4,m.n))*.2; a,b=m.accel(p,q); fp,fq=m.fluxes(p,v,q,w); eps=1e-5
        ep,eq=m.densities(p+eps*v,v+eps*a,q+eps*w,w+eps*b); en,em=m.densities(p-eps*v,v-eps*a,q-eps*w,w-eps*b); W=m.g*p*p*w/2
        self.assertLess(max(abs((ep-en)/(2*eps)+m.divergence(fp)+W)),1e-6); self.assertLess(max(abs((eq-em)/(2*eps)+m.divergence(fq)-W)),1e-6)
    def test_work_ledger(self):
        m=Model(n=64,q0=.7); r=m.evolve(m.initial(width=1.5),tmax=2); self.assertLess(r['max_total_energy_error'],1e-8); self.assertLess(r['max_local_scalar_residual'],1e-8); self.assertLess(r['max_local_material_residual'],1e-8); self.assertLess(r['max_integrated_work_error'],1e-8)
    def test_zero_seed(self):
        m=Model(n=32,q0=.8); r=m.evolve(m.initial(seed=0),tmax=1); self.assertEqual(r['records'][-1]['max_phi'],0)
    def test_uncoupled(self):
        m=Model(n=32,g=0); r=m.evolve(m.initial(),tmax=1); self.assertEqual(r['records'][-1]['work_to_material'],0)
    def test_linear_dispersion(self):
        m=Model(n=64,g=0); p=np.cos(2*np.pi*m.x/m.L); z=np.zeros(m.n); r=m.evolve(np.array([z,z,p,z]),tmax=.8); omega=math.sqrt(m.K/m.J+4*m.cmat**2/m.h**2*math.sin(math.pi/m.n)**2); self.assertLess(max(abs(r['final_state'][2]-p*math.cos(omega*.8))),1e-9)
    def test_dispersion_convergence(self):
        errors=[]
        for n in (32,64,128):
            m=Model(n=n,g=0); k=2*np.pi/m.L; om=math.sqrt(m.K/m.J+m.cmat**2*k*k); d=math.sqrt(m.K/m.J+4*m.cmat**2/m.h**2*math.sin(math.pi/n)**2); errors.append(abs(om-d))
        self.assertTrue(all(3.9<errors[i]/errors[i+1]<4.1 for i in (0,1)))
    def test_probe_zero(self): self.assertEqual(probe_acceleration(1,0,1,1),0)
    def test_probe_sign(self): self.assertEqual(probe_acceleration(2,1e-15,1,.1),-probe_acceleration(-2,1e-15,1,.1))
    def test_probe_bad_length(self):
        with self.assertRaises(ValueError): probe_acceleration(1,1,1,0)
    def test_invalid_state(self):
        with self.assertRaises(ValueError): Model().evolve(np.zeros((3,128)))
    def test_compact_initial(self):
        m=Model(); y=m.initial(); self.assertTrue(np.all(y[0,abs(m.x)>=.65]==0))
    def test_completed_square(self):
        m=Model(q0=.8); p,q=.7,-.3; direct=.5*(m.m2-m.g*q)*p*p+.25*m.lam*p**4+.5*m.K*(q-m.q0)**2; factored=.5*(m.m2-m.g*m.q0)*p*p+.25*m.effective_quartic*p**4+.5*m.K*(q-m.q0-m.g*p*p/(2*m.K))**2; self.assertAlmostEqual(direct,factored)
