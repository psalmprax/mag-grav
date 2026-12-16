"""Reciprocal collective material/scalar toy Hamiltonian, dimensionless.
Radial u=r*phi on [0,L], Dirichlet ends; energy divided by 4*pi.
q is a single collective coordinate, NOT a local causal material field or
measured magnetite phase fraction. The finite box is not an isolated apparatus.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

@dataclass(frozen=True)
class Model:
    n: int=32  # cells per source radius
    L: int=4
    m: float=1.
    k0sq: float=1.
    g: float=8.
    K: float=20.
    J: float=4.
    q0: float=0.
    def __post_init__(self):
        if type(self.n) is not int or not 8<=self.n<=128 or type(self.L) is not int or not 2<=self.L<=8 or self.n*self.L>512:
            raise ValueError('grid outside supported domain')
        if not all(math.isfinite(x) for x in (self.m,self.k0sq,self.g,self.K,self.J,self.q0)) or not (0.05<=self.m<=10 and 0<=self.k0sq<=30 and 0<=self.g<=30 and 0<self.K<=1000 and .05<=self.J<=1000 and abs(self.q0)<=3):
            raise ValueError('parameters outside supported domain')
        if self.K<=self.g**2*self.volume/2:
            raise ValueError('quartic coercivity not certified')
    @property
    def h(self): return 1/self.n
    @property
    def r(self): return np.arange(1,self.n*self.L)*self.h
    @property
    def wi(self):
        w=np.zeros(self.n*self.L-1); w[:self.n-1]=self.h; w[self.n-1]=self.h/2; return w
    @property
    def volume(self): return float(np.dot(self.wi,self.r**2))
    @property
    def quart(self): return self.wi/self.r**2
    @property
    def margin(self): return 1-self.g**2*self.volume/(2*self.K)
    def diag(self,q): return 2/self.h+(self.h-self.wi)*self.m**2-self.wi*(self.k0sq+self.g*q)
    def linear(self,u,q):
        z=self.diag(q)*u; z[:-1]-=u[1:]/self.h; z[1:]-=u[:-1]/self.h; return z
    def S(self,u): return float(np.dot(self.wi,u*u))
    def qeq(self,u): return self.q0+self.g*self.S(u)/(2*self.K)
    def field_energy(self,u,v,q):
        return float(.5*self.h*np.dot(v,v)+.5*np.dot(u,self.linear(u,q))+.25*np.dot(self.quart,u**4))
    def material_energy(self,q,p): return .5*self.J*p*p+.5*self.K*(q-self.q0)**2
    def reduced(self,u): return self.field_energy(u,np.zeros_like(u),self.qeq(u))+self.material_energy(self.qeq(u),0)
    def grad(self,u): return self.linear(u,self.qeq(u))+self.quart*u**3
    def hessian(self,u):
        w=self.wi*u; n=len(u); off=np.full(n-1,-1/self.h)
        return np.diag(self.diag(self.qeq(u))+3*self.quart*u*u)+np.diag(off,1)+np.diag(off,-1)-self.g**2/self.K*np.outer(w,w)
    def eigen(self,q):
        return eigh_tridiagonal(self.diag(q)/self.h,np.full(len(self.r)-1,-1/self.h**2),select='i',select_range=(0,0))
    def continuum_threshold(self):
        a=self.m/math.tanh(self.m*(self.L-1))
        return brentq(lambda k:k*math.cos(k)+a*math.sin(k),math.pi/2,math.pi)**2
    def static(self):
        eig,vec=self.eigen(self.q0); lam=float(eig[0]); z=np.abs(vec[:,0])/math.sqrt(self.h)
        if abs(lam)<1e-8: raise ValueError('near discrete threshold')
        if lam>0: u=np.zeros_like(z)
        else:
            quart=np.dot(self.quart,z**4)-self.g**2*self.S(z)**2/(2*self.K)
            u=z*math.sqrt(-lam/quart)
            for i in range(80):
                grad=self.grad(u)
                if np.max(np.abs(grad))/self.h<2e-8: break
                d=np.linalg.solve(self.hessian(u),-grad)
                if np.dot(d,grad)>=0: d=-grad/self.h
                step=1.; E=self.reduced(u)
                for _ in range(60):
                    new=u+step*d
                    if np.min(new)>0 and self.reduced(new)<=E+1e-4*step*np.dot(grad,d)+1e-13: break
                    step*=.5
                else: raise RuntimeError('static line search failed')
                u=new
            else: raise RuntimeError('static solver failed')
        ev=float(np.linalg.eigvalsh(self.hessian(u)/self.h)[0]); residual=float(np.max(np.abs(self.grad(u)))/self.h)
        if ev<=0 or residual>2e-8: raise RuntimeError('stationary branch verification failed')
        return dict(q=self.qeq(u),surface=float(u[self.n-1]),center=float(u[0]/self.h),energy=self.reduced(u),material_energy=self.material_energy(self.qeq(u),0),scalar_energy=self.field_energy(u,np.zeros_like(u),self.qeq(u)),minimum_reduced_hessian=ev,residual=residual,zero_branch_eigenvalue=lam,quartic_margin=self.margin)
    def evolve(self,qinit=.8,seed=.01,tmax=12.,rtol=1e-9):
        if not all(math.isfinite(x) for x in (qinit,seed,tmax,rtol)) or not (-3<=qinit<=3 and 0<=seed<=.1 and 0<tmax<=30 and 1e-12<=rtol<=1e-5): raise ValueError('invalid evolution controls')
        N=len(self.r); r=self.r; u=seed*r*np.exp(-r*r)*(1-r/self.L); y=np.r_[u,np.zeros(N),qinit,0.,0.]
        def rhs(t,y):
            u,v,q,p=y[:N],y[N:2*N],y[-3],y[-2]; S=self.S(u)
            return np.r_[v,-(self.linear(u,q)+self.quart*u**3)/self.h,p,(-self.K*(q-self.q0)+self.g*S/2)/self.J,self.g*S*p/2]
        sol=solve_ivp(rhs,(0,tmax),y,method='DOP853',rtol=rtol,atol=rtol*.01,max_step=self.h/2,t_eval=np.linspace(0,tmax,301))
        if not sol.success or not np.isfinite(sol.y).all(): raise RuntimeError('evolution failed')
        F=np.array([self.field_energy(y[:N],y[N:2*N],y[-3]) for y in sol.y.T]); M=np.array([self.material_energy(y[-3],y[-2]) for y in sol.y.T]); E=F+M; W=sol.y[-1]; q=sol.y[-3]; surf=sol.y[self.n-1]
        return dict(initial_energy=float(E[0]),final_energy=float(E[-1]),max_energy_error=float(np.max(abs(E-E[0]))),max_material_work_error=float(np.max(abs(M-M[0]-W))),max_scalar_work_error=float(np.max(abs(F-F[0]+W))),initial_material_energy=float(M[0]),final_material_energy=float(M[-1]),initial_scalar_energy=float(F[0]),final_scalar_energy=float(F[-1]),maximum_scalar_energy=float(max(F)),maximum_abs_surface=float(max(abs(surf))),maximum_q=float(max(q)),minimum_q=float(min(q)),final_q=float(q[-1]),samples=[dict(t=float(t),q=float(a),surface=float(b),material_energy=float(c),scalar_energy=float(d)) for t,a,b,c,d in zip(sol.t,q,surf,M,F)])

class CollectiveTests(unittest.TestCase):
    def test_bad_grid(self):
        with self.assertRaises(ValueError): Model(n=0)
    def test_noncoercive(self):
        with self.assertRaises(ValueError): Model(K=1)
    def test_margin(self): self.assertGreater(Model().margin,0)
    def test_volume(self): self.assertAlmostEqual(Model(n=128).volume,1/3,places=4)
    def test_ground(self):
        a=Model().static(); self.assertEqual(a['surface'],0); self.assertEqual(a['energy'],0)
    def test_active(self):
        a=Model(q0=.6).static(); self.assertGreater(a['surface'],0); self.assertGreater(a['q'],.6); self.assertLess(a['energy'],0)
    def test_reciprocity(self):
        m=Model(); u=.1*m.r*np.exp(-m.r); q=m.qeq(u); self.assertAlmostEqual(m.K*(q-m.q0),m.g*m.S(u)/2)
    def test_gradient(self):
        m=Model(n=8); u=.2*m.r*np.exp(-m.r); d=np.cos(m.r); h=1e-6
        self.assertAlmostEqual((m.reduced(u+h*d)-m.reduced(u-h*d))/(2*h),np.dot(m.grad(u),d),places=7)
    def test_hessian(self):
        m=Model(n=8); u=.2*m.r*np.exp(-m.r); d=np.cos(m.r); h=1e-6
        np.testing.assert_allclose((m.grad(u+h*d)-m.grad(u-h*d))/(2*h),m.hessian(u)@d,atol=1e-8)
    def test_z2(self):
        m=Model(); u=.1*m.r*np.exp(-m.r); self.assertEqual(m.reduced(u),m.reduced(-u))
    def test_decoupled(self): self.assertEqual(Model(g=0,q0=1).static()['surface'],0)
    def test_threshold(self):
        m=Model(); q=(m.continuum_threshold()-m.k0sq)/m.g; self.assertLess(abs(m.eigen(q)[0][0]),.005)
    def test_grid_refinement(self):
        a,b,c=[Model(n=n,q0=.6).static()['surface'] for n in (16,32,64)]; self.assertGreater(abs(a-b)/abs(b-c),3.5)
    def test_energy(self): self.assertLess(Model(n=16).evolve(tmax=3)['max_energy_error'],1e-7)
    def test_work(self):
        a=Model(n=16).evolve(tmax=3); self.assertLess(max(a['max_material_work_error'],a['max_scalar_work_error']),1e-7)
    def test_exact_zero_seed(self): self.assertEqual(Model(n=8).evolve(seed=0,tmax=2)['maximum_abs_surface'],0)
    def test_no_drive(self): self.assertEqual(Model(n=8).evolve(qinit=0,seed=0,tmax=2)['initial_energy'],0)
    def test_invalid_time(self):
        with self.assertRaises(ValueError): Model().evolve(tmax=0)
