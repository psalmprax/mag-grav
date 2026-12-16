"""Homogeneous spatially flat Jordan-frame scalar-gravity evolution, G=c=1.
A=1+xi*phi^2, V=V0+m2*phi^2/2; xi,m2,V0 nonnegative.
No electromagnetic field, material model, local vehicle geometry or global proof.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
import unittest
import sympy as s

@dataclass(frozen=True)
class Model:
    xi: float=0.
    m2: float=0.
    V0: float=0.
    def __post_init__(self):
        if not all(math.isfinite(x) and x>=0 for x in (self.xi,self.m2,self.V0)):
            raise ValueError('finite nonnegative model parameters required')
    def terms(self,p):
        return 1+self.xi*p*p,2*self.xi*p,2*self.xi,self.V0+self.m2*p*p/2,self.m2*p
    def constraint(self,y):
        p,v,H,loga=y; A,Ap,_,V,_=self.terms(p)
        return 3*A*H*H+3*H*Ap*v-8*math.pi*(v*v/2+V)
    def initial(self,p,v,branch=1,loga=0.):
        if branch not in (-1,1) or not all(math.isfinite(x) for x in (p,v,loga)):
            raise ValueError('finite state and expanding/contracting branch required')
        A,Ap,_,V,_=self.terms(p)
        b=3*Ap*v; c=8*math.pi*(v*v/2+V); d=math.hypot(b,math.sqrt(12*A*c))
        # stable quadratic roots; handle zero-energy degenerate case
        H=0. if c==0 else ((2*c/(d+b)) if b>=0 else (d-b)/(6*A)) if branch==1 else ((-2*c/(d-b)) if b<=0 else (-d-b)/(6*A))
        return np.array([p,v,H,loga],dtype=float)
    def rhs(self,t,y):
        p,v,H,loga=y; A,Ap,App,V,Vp=self.terms(p)
        r1=-(8*math.pi+App)*v*v+H*Ap*v
        r2=-3*H*v-Vp+3*Ap*H*H/(4*math.pi)
        Hd=(r1-Ap*r2)/(2*A+3*Ap*Ap/(8*math.pi))
        vd=r2+3*Ap*Hd/(8*math.pi)
        return np.array([v,vd,Hd,H])
    def evolve(self,y0,duration,rtol=1e-10,atol=1e-12,samples=101):
        y=np.asarray(y0,dtype=float)
        if y.shape!=(4,) or not np.all(np.isfinite(y)) or not math.isfinite(duration) or duration<=0 or not isinstance(samples,int) or samples<2 or not (0<rtol<1 and 0<atol<1):
            raise ValueError('invalid integration arguments')
        A,Ap,_,V,_=self.terms(y[0]); scale=1+abs(3*A*y[2]**2)+abs(3*y[2]*Ap*y[1])+8*math.pi*(y[1]**2/2+V)
        if not math.isfinite(scale) or abs(self.constraint(y))>1e-12*scale: raise ValueError('initial Friedmann constraint violated')
        sol=solve_ivp(self.rhs,(0,duration),y,t_eval=np.linspace(0,duration,samples),method='DOP853',rtol=rtol,atol=atol)
        if not sol.success or not np.all(np.isfinite(sol.y)): raise RuntimeError(sol.message)
        residuals=np.array([self.constraint(z) for z in sol.y.T])
        return sol.t,sol.y.T,residuals

def symbolic_constraint_identity():
    A,Ap,App,H,v,V,Vp=s.symbols('A Ap App H v V Vp',real=True)
    Hd,vd=s.symbols('Hd vd',real=True)
    r1=2*A*Hd+Ap*vd+(8*s.pi+App)*v*v-H*Ap*v
    r2=vd+3*H*v+Vp-3*Ap*(Hd+2*H*H)/(8*s.pi)
    cd=3*Ap*v*H**2+6*A*H*Hd+3*Hd*Ap*v+3*H*App*v*v+3*H*Ap*vd-8*s.pi*v*(vd+Vp)
    return s.expand(cd-3*H*r1+8*s.pi*v*r2)

class Tests(unittest.TestCase):
    def test_identity(self): self.assertEqual(symbolic_constraint_identity(),0)
    def test_minkowski(self):
        m=Model(); _,y,c=m.evolve(m.initial(.2,0),1); np.testing.assert_allclose(y,np.tile([.2,0,0,0],(101,1))); self.assertEqual(max(abs(c)),0)
    def test_de_sitter(self):
        m=Model(V0=.01); initial=m.initial(0,0); t,y,c=m.evolve(initial,2); np.testing.assert_allclose(y[:,3],initial[2]*t,atol=1e-12); np.testing.assert_allclose(y[:,2],initial[2]); self.assertLess(max(abs(c)),1e-12)
    def test_massless_analytic(self):
        m=Model(); initial=m.initial(.1,.2); H=initial[2]; t,y,c=m.evolve(initial,2); u=1+3*H*t
        np.testing.assert_allclose(y[:,2],H/u,rtol=2e-9); np.testing.assert_allclose(y[:,1],.2/u,rtol=2e-9); np.testing.assert_allclose(y[:,0],.1+.2/(3*H)*np.log(u),rtol=2e-9); np.testing.assert_allclose(y[:,3],np.log(u)/3,atol=1e-10)
    def test_nonminimal_constraint(self):
        m=Model(2,.4,.01); _,y,c=m.evolve(m.initial(.2,.3),3); self.assertLess(max(abs(c)),1e-8)
    def test_convergence(self):
        m=Model(2,.4,.01); y0=m.initial(.2,.3); a=m.evolve(y0,3,1e-6,1e-8)[1]; b=m.evolve(y0,3,1e-9,1e-11)[1]; c=m.evolve(y0,3,1e-12,1e-14)[1]; self.assertLess(np.max(abs(b-c)),np.max(abs(a-c))/10)
    def test_branches(self):
        m=Model(2,.4,.01)
        for v in [-.3,.3]:
            for branch in [-1,1]:
                y=m.initial(.2,v,branch); self.assertGreater(branch*y[2],0); self.assertAlmostEqual(m.constraint(y),0)
    def test_contracting_analytic(self):
        m=Model(); y0=m.initial(0,.1,-1); t,y,c=m.evolve(y0,.2); np.testing.assert_allclose(y[:,2],y0[2]/(1+3*y0[2]*t),rtol=1e-9)
    def test_reject_constraint(self):
        with self.assertRaises(ValueError): Model().evolve([0,.2,0,0],1)
    def test_reject_parameters(self):
        for x in [-1,float('nan'),float('inf')]:
            with self.assertRaises(ValueError): Model(x)
    def test_reject_duration(self):
        with self.assertRaises(ValueError): Model().evolve([0,0,0,0],0)
    def test_independent_covariant_residual(self):
        # At a single time, quadratic Taylor jets reproduce the full local field equations.
        from r12_nonminimal import verify_nonminimal
        t,x,y,z=s.symbols('t x y z',real=True); p=s.Symbol('p',real=True)
        # Exact manufactured nonminimal de Sitter: phi=1, A=2, V=3/(4pi), V'=3/(4pi).
        a=s.exp(t); g=s.diag(-1,a*a,a*a,a*a)
        q=verify_nonminimal(g,(t,x,y,z),s.zeros(4),1,p,1+p*p,V=3*p*p/(4*s.pi))
        # V' required is 3/(2pi), matching this potential.
        self.assertTrue(q['equations_verified'])
        m=Model(1,3/(2*math.pi),0); np.testing.assert_allclose(m.rhs(0,[1,0,1,0]),[0,0,0,1],atol=1e-13)
