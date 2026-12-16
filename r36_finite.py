"""Finite spherical material, static local order parameter, exact linear exterior.
Dimensionless toy energy, no measured material mapping or metric backreaction.
The material exists only at r<=R; natural zero normal gradient at its surface.
"""
from dataclasses import dataclass
import math, unittest
import numpy as np
from scipy.linalg import eigh_tridiagonal, cho_factor, cho_solve
from scipy.integrate import solve_bvp, quad
from r33_threshold import critical, solve

C=299792458.; G=6.67430e-11

@dataclass(frozen=True)
class Model:
    n:int=128
    m:float=1.
    m2:float=1.
    g:float=8.
    K:float=40.
    D:float=2.
    lam:float=1.
    q0:float=.9
    def __post_init__(self):
        if type(self.n) is not int or not 32<=self.n<=512: raise ValueError('grid')
        if not all(map(math.isfinite,(self.m,self.m2,self.g,self.K,self.D,self.lam,self.q0))) or not (.05<=self.m<=10 and 0<=self.m2<=20 and 0<=self.g<=20 and 1<=self.K<=1000 and 0<=self.D<=100 and 0<self.lam<=20 and -2<=self.q0<=2): raise ValueError('parameters')
        if self.lam-self.g**2/(2*self.K)<=1e-8: raise ValueError('coercivity')
    def matrices(self):
        n=self.n; h=1/n; r=np.arange(1,n+1)*h; w=np.full(n,h); w[-1]/=2
        d=np.full(n,2/h); d[-1]=1/h+self.m
        off=np.full(n-1,-1/h)
        H=np.diag(d+(self.m2-self.g*self.q0)*w)+np.diag(off,1)+np.diag(off,-1)
        B=self.D*(r[:-1]+h/2)**2/h
        A=np.diag(self.K*w*r*r+np.r_[B,0]+np.r_[0,B])-np.diag(B,1)-np.diag(B,-1)
        return r,w,H,A
    def static(self):
        r,w,H,A=self.matrices(); h=1/self.n; c=cho_factor(A); Ai=cho_solve(c,np.eye(self.n)); quart=self.lam*w/r**2
        ev,z=eigh_tridiagonal(np.diag(H)/w,np.diag(H,1)/np.sqrt(w[:-1]*w[1:]),select='i',select_range=(0,0)); eig=float(ev[0]); exact=critical(self.m)**2+self.m2-self.g*self.q0
        if abs(exact)<1e-8 or (eig>0)!=(exact>0): return dict(status='threshold_unresolved',zero_eigen=eig,continuum_eigen=exact)
        def calc(u):
            v=w*u; dq=Ai@(self.g*w*u*u/2); grad=H@u+quart*u**3-self.g*v*dq
            E=.5*(np.sum(np.diff(np.r_[0.,u])**2)/h+self.m*u[-1]**2+(self.m2-self.g*self.q0)*np.dot(w,u*u))+.25*np.dot(quart,u**4)-self.g/4*np.dot(w*u*u,dq)
            Hess=H+np.diag(3*quart*u*u-self.g*w*dq)-self.g**2*(v[:,None]*Ai*v[None,:])
            return E,grad,Hess,dq
        u=np.zeros(self.n)
        if eig<0:
            z=np.abs(z[:,0])/np.sqrt(w); src=w*z*z
            quart_eff=np.dot(quart,z**4)-self.g**2/2*src@(Ai@src)
            u=z*math.sqrt(-eig/quart_eff)
            for i in range(100):
                E,grad,Hess,dq=calc(u)
                if max(abs(grad/w))<5e-8: break
                step=np.linalg.solve(Hess,-grad)
                if grad@step>=0: step=-grad/w
                t=1.
                for _ in range(60):
                    new=u+t*step
                    if min(new)>0 and calc(new)[0]<=E+1e-4*t*(grad@step)+1e-13: break
                    t*=.5
                else: raise RuntimeError('line search')
                u=new
            else: raise RuntimeError('nonconvergence')
        E,grad,Hess,dq=calc(u); residual=float(max(abs(grad/w))); eigmin=float(np.linalg.eigvalsh(Hess/np.sqrt(w[:,None]*w[None,:]))[0]); qres=float(max(abs(A@dq-self.g*w*u*u/2)))
        if eigmin<=0 or residual>5e-8 or qres>1e-8: raise RuntimeError('stationary acceptance')
        if eig<0 and (E>=0 or min(u)<=0): raise RuntimeError('nonzero branch acceptance')
        return dict(status='activated' if eig<0 else 'stable_zero',surface=float(u[-1]),center=float(u[0]/h),q_center=float(self.q0+dq[0]),q_surface=float(self.q0+dq[-1]),relative_energy=float(4*np.pi*E),exterior_energy=float(2*np.pi*(1+self.m)*u[-1]**2),material_energy=float(2*np.pi*dq@(A@dq)),scalar_residual=residual,material_residual=qres,minimum_reduced_hessian=eigmin,zero_eigen=eig,continuum_eigen=exact)
    def independent(self):
        if self.D<=0 or self.g*self.q0-self.m2<=critical(self.m)**2+.1: raise ValueError('collocation domain')
        r=np.linspace(0,1,100); k=critical(self.m); p=np.sinc(k*r/np.pi)*math.sqrt((self.g*self.q0-self.m2-k*k)/(self.lam-self.g**2/(2*self.K)))
        q=self.q0+self.g*p*p/(2*self.K)
        def rhs(r,y):
            f,fp,q,qp=y
            return np.vstack((fp,(self.m2-self.g*q)*f+self.lam*f**3,qp,(self.K*(q-self.q0)-self.g*f*f/2)/self.D))
        res=solve_bvp(rhs,lambda a,b:np.array([a[1],a[3],b[1]+(1+self.m)*b[0],b[3]]),r,np.vstack((p,np.gradient(p,r),q,np.gradient(q,r))),S=np.diag([0.,-2.,0.,-2.]),tol=1e-9,max_nodes=10000)
        if not res.success or min(res.y[0])<=0: raise RuntimeError('collocation failed')
        return dict(center=float(res.y[0,0]),surface=float(res.y[0,-1]),q_center=float(res.y[2,0]),q_surface=float(res.y[2,-1]))

def exterior_budget(a,R,muR,beta):
    """Canonical dimensionless field chi=phi_c/Mpl, G bare Einstein-frame G.
    Static weak-field test probe, A=exp(beta*chi), exact linear Yukawa exterior.
    E is positive exterior field energy only, NOT total preparation energy.
    """
    if not all(map(math.isfinite,(a,R,muR,beta))) or not (0<=a<=1e5 and 1e-6<=R<=1e5 and 0<=muR<=100 and 1e-12<=abs(beta)<=1e6): raise ValueError('budget domain')
    chi=a*R/(C*C*abs(beta)*(1+muR)); E=C**4/(4*G)*R*(1+muR)*chi**2
    return dict(surface_chi=chi,exterior_energy_J=E,exterior_mass_equivalent_kg=E/C**2,exterior_compactness=2*G*E/(R*C**4),range_m=None if muR==0 else R/muR,conformal_log_amplitude=abs(beta)*chi)

def exterior_ratio(r_over_R,muR):
    if not all(map(math.isfinite,(r_over_R,muR))) or r_over_R<1 or muR<0: raise ValueError('exterior domain')
    x=r_over_R
    return math.exp(-muR*(x-1))*(1+muR*x)/((1+muR)*x*x)

class FiniteTests(unittest.TestCase):
    def test_bad_params(self):
        for kw in ({'n':8},{'D':-1},{'m':0},{'K':1},{'q0':float('nan')}):
            with self.assertRaises(ValueError): Model(**kw)
    def test_inactive(self): self.assertEqual(Model(q0=0).static()['surface'],0)
    def test_threshold(self): self.assertEqual(Model(q0=(critical(1)**2+1)/8).static()['status'],'threshold_unresolved')
    def test_active(self):
        r=Model().static(); self.assertGreater(r['surface'],0); self.assertGreater(r['minimum_reduced_hessian'],0); self.assertLess(r['relative_energy'],0)
    def test_material_balance(self): self.assertLess(Model().static()['material_residual'],1e-8)
    def test_scalar_balance(self): self.assertLess(Model().static()['scalar_residual'],5e-8)
    def test_local_response(self):
        r=Model().static(); self.assertGreater(r['q_center'],r['q_surface']); self.assertGreater(r['q_surface'],.9)
    def test_zero_gradient_stiffness_limit(self):
        m=Model(D=0,n=128); r=m.static(); k=math.sqrt(m.g*m.q0-m.m2); ref=solve(k,m.m,n=128); self.assertAlmostEqual(r['surface'],ref['surface']/math.sqrt(m.lam-m.g**2/(2*m.K)),places=7)
    def test_collocation(self):
        m=Model(n=512); a=m.static(); b=m.independent(); self.assertLess(abs(a['surface']-b['surface']),2e-5); self.assertLess(abs(a['q_surface']-b['q_surface']),2e-5)
    def test_convergence(self):
        a,b,c=[Model(n=n).static()['surface'] for n in (64,128,256)]; self.assertTrue(3.5<abs(a-b)/abs(b-c)<4.5)
    def test_exterior_energy_integral(self):
        r=Model().static(); s=r['surface']; m=1.; integ=quad(lambda x:2*math.pi*s*s*math.exp(-2*m*(x-1))*((m+1/x)**2+m*m),1,np.inf)[0]; self.assertAlmostEqual(integ,r['exterior_energy'],places=9)
    def test_budget_identity(self):
        b=exterior_budget(8.825985,.1,1,1); self.assertAlmostEqual(b['exterior_energy_J']/(8.825985**2*.1**3/(8*G)),1)
    def test_budget_beta_scaling(self): self.assertAlmostEqual(exterior_budget(1,.1,1,.1)['exterior_energy_J']/exterior_budget(1,.1,1,1)['exterior_energy_J'],100)
    def test_budget_massless(self): self.assertIsNone(exterior_budget(1,.1,0,1)['range_m'])
    def test_budget_invalid(self):
        for args in ((1,0,1,1),(1,1,-1,1),(1,1,1,0)):
            with self.assertRaises(ValueError): exterior_budget(*args)
    def test_exterior_force_decay(self): self.assertEqual(exterior_ratio(1,1),1); self.assertEqual(exterior_ratio(2,0),.25); self.assertLess(exterior_ratio(2,1),.25)
