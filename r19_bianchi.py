"""Homogeneous Bianchi I Einstein–Maxwell–scalar dynamics, G=c=1.
Action R/(16 pi) - (grad q)^2/2 - V(q) - f(q) F^2/4.
Parallel homogeneous electric and magnetic fields along x; no spatial gradients,
charges, material boundaries or asymptotically flat vehicle. Fluxes normalized
in rationalized EM units (F here = F in r11_scalar_action / sqrt(4*pi)).
"""
from dataclasses import dataclass
import math, unittest
import numpy as np
from scipy.integrate import solve_ivp

@dataclass(frozen=True)
class BianchiEM:
    coupling: float=1.2
    mu: float=.5
    lam: float=0.
    electric: float=.04
    magnetic: float=0.
    def __post_init__(self):
        if not np.isfinite([self.coupling,self.mu,self.lam,self.electric,self.magnetic]).all() or abs(self.coupling)>10 or not 0<=self.mu<=10 or not 0<=self.lam<=20 or max(abs(self.electric),abs(self.magnetic))>1:
            raise ValueError('unsupported parameters')
    def split(self,y):
        y=np.asarray(y,dtype=float)
        if y.shape!=(8,) or not np.isfinite(y).all(): raise ValueError('invalid state')
        L,H,q,p=y[:3],y[3:6],y[6],y[7]
        if max(abs(L))>20 or max(abs(H))>100 or abs(q)>20 or abs(p)>100 or abs(self.coupling*q)>40: raise ValueError('outside supported state domain')
        return L,H,q,p
    def sources(self,y):
        L,H,q,p=self.split(y); V=.5*self.mu**2*q*q+.25*self.lam*q**4; e=self.coupling*q; l=2*(L[1]+L[2]);
        re=.5*self.electric**2*math.exp(-e-l); rb=.5*self.magnetic**2*math.exp(e-l); rem=re+rb
        rho=.5*p*p+V+rem; press=.5*p*p-V+rem*np.array([-1.,1.,1.]);
        return rho,press,re,rb,V
    def constraint(self,y):
        _,H,_,_=self.split(y);rho,*_=self.sources(y); return float(H[0]*H[1]+H[1]*H[2]+H[2]*H[0]-8*math.pi*rho)
    def initial(self,q=0.,p=0.,log_scale=(0.,0.,0.),shear=(0.,0.,0.),expanding=True):
        sh=np.asarray(shear,float)
        if sh.shape!=(3,) or not np.isfinite(sh).all() or abs(sh.sum())>1e-12 or not isinstance(expanding,bool): raise ValueError('trace-free shear required')
        sh=sh-sh.mean(); y=np.r_[np.asarray(log_scale,float),sh,q,p];rho,*_=self.sources(y)
        h=math.sqrt((8*math.pi*rho+.5*(sh@sh))/3)*(1 if expanding else -1);y[3:6]+=h;self.split(y);return y
    def rhs(self,t,y):
        L,H,q,p=self.split(y);rho,press,re,rb,V=self.sources(y); theta=H.sum()
        dH=4*math.pi*(rho+2*press-press.sum())-theta*H
        dp=-theta*p-self.mu**2*q-self.lam*q**3+self.coupling*(re-rb)
        return np.r_[H,dH,p,dp]
    def continuity(self,y):
        """Independent analytic derivative of rho plus directional pressure work."""
        L,H,q,p=self.split(y);rho,press,re,rb,V=self.sources(y);dp=self.rhs(0,y)[7]
        de=(-self.coupling*p-2*(H[1]+H[2]))*re
        db=(self.coupling*p-2*(H[1]+H[2]))*rb
        dr=p*dp+(self.mu**2*q+self.lam*q**3)*p+de+db
        return float(dr+H@(rho+press))
    def constraint_propagation(self,y):
        _,H,q,p=self.split(y);v=self.rhs(0,y);dH=v[3:6];rho,press,*_=self.sources(y)
        dr=self.continuity(y)-H@(rho+press)
        dc=H.sum()*dH.sum()-H@dH-8*math.pi*dr
        return float(dc+2*H.sum()*self.constraint(y))
    def evolve(self,y,t_end=.8,rtol=1e-10,samples=101):
        self.split(y);rho,*_=self.sources(y); H=np.asarray(y)[3:6]
        if abs(self.constraint(y))>1e-10*max(8*math.pi*rho,float(H@H),1e-30): raise ValueError('initial Einstein constraint not satisfied')
        if not np.isfinite([t_end,rtol]).all() or not 0<t_end<=10 or not 1e-13<=rtol<=1e-4 or type(samples) is not int or not 2<=samples<=2001: raise ValueError('unsupported integration settings')
        sol=solve_ivp(self.rhs,(0,t_end),np.asarray(y,float),method='DOP853',rtol=rtol,atol=rtol*.01,t_eval=np.linspace(0,t_end,samples),max_step=.2)
        if not sol.success: raise RuntimeError(sol.message)
        states=sol.y.T; sources=np.array([[r,re,rb] for r,_,re,rb,_ in map(self.sources,states)]); C=np.array(list(map(self.constraint,states))); cont=np.array(list(map(self.continuity,states)))
        return dict(time=sol.t,state=states,rho=sources[:,0],electric=sources[:,1],magnetic=sources[:,2],constraint=C,max_constraint=float(max(abs(C))),max_continuity=float(max(abs(cont))))

def symbolic_identities():
    """Exact off-shell constraint propagation and matter continuity, independent algebra."""
    import sympy as s
    x,y,z,p,q,g,e,b,u,v=s.symbols('Hx Hy Hz p q g re rb V Vprime',real=True)
    H=s.Matrix([x,y,z]); theta=x+y+z; rho=p*p/2+u+e+b; P=s.Matrix([p*p/2-u-e-b,p*p/2-u+e+b,p*p/2-u+e+b]);
    dp=-theta*p-v+g*(e-b); dr=p*dp+v*p+e*(-g*p-2*(y+z))+b*(g*p-2*(y+z)); dH=4*s.pi*(s.ones(3,1)*(rho-sum(P))+2*P)-theta*H; C=x*y+y*z+z*x-8*s.pi*rho
    return s.expand(dr+sum(H[i]*(rho+P[i]) for i in range(3))),s.expand(theta*sum(dH)-H.dot(dH)-8*s.pi*dr+2*theta*C)

class Tests(unittest.TestCase):
    def test_vacuum(self):
        m=BianchiEM(electric=0); z=m.evolve(m.initial());np.testing.assert_array_equal(z['state'],0)
    def test_initial_constraint(self):
        m=BianchiEM(magnetic=.02); y=m.initial(q=.7,p=.03,shear=(.03,-.01,-.02),log_scale=(.2,.3,-.1));self.assertAlmostEqual(m.constraint(y),0,places=13)
    def test_kasner(self):
        m=BianchiEM(electric=0,mu=0); ex=np.array([-1/3,2/3,2/3]); y=m.initial(shear=ex-1/3);t=.8;z=m.evolve(y,t)['state'][-1];np.testing.assert_allclose(z[:3],ex*np.log1p(t),atol=1e-10);np.testing.assert_allclose(z[3:6],ex/(1+t),atol=1e-10)
    def test_stiff_flrw(self):
        m=BianchiEM(electric=0,mu=0);p=.1;y=m.initial(p=p);h=y[3];t=.8;z=m.evolve(y,t)['state'][-1];np.testing.assert_allclose(z[:3],np.log1p(3*h*t)/3,atol=1e-11);self.assertAlmostEqual(z[6],p*np.log1p(3*h*t)/(3*h),places=10);self.assertAlmostEqual(z[7],p/(1+3*h*t),places=10)
    def test_em_anisotropy(self):
        m=BianchiEM(coupling=0);y=m.initial();v=m.rhs(0,y);self.assertAlmostEqual(v[4]-v[3],16*math.pi*m.sources(y)[2]);z=m.evolve(y)['state'][-1];self.assertGreater(z[4],z[3]);self.assertEqual(z[4],z[5])
    def test_scalar_activation(self):
        m=BianchiEM(mu=0);y=m.initial();self.assertGreater(m.rhs(0,y)[7],0);self.assertGreater(m.evolve(y)['state'][-1,6],0)
    def test_duality(self):
        a=BianchiEM(electric=.04,magnetic=.03);b=BianchiEM(electric=.03,magnetic=.04,coupling=-a.coupling);y=a.initial(q=.2,p=.1);z=b.initial(q=.2,p=.1);np.testing.assert_allclose(a.evolve(y)['state'],b.evolve(z)['state'],atol=1e-12)
    def test_balanced_fields(self):
        m=BianchiEM(electric=.04,magnetic=.04,mu=0);z=m.evolve(m.initial());np.testing.assert_array_equal(z['state'][:,6:],0)
    def test_constraint_conservation(self):
        m=BianchiEM(electric=.2,magnetic=.13,lam=.2);z=m.evolve(m.initial(q=.3,p=.1,shear=(.03,-.02,-.01)),1.5);self.assertLess(z['max_constraint'],1e-9);self.assertLess(z['max_continuity'],1e-13)
    def test_exact_identities(self): self.assertEqual(symbolic_identities(),(0,0))
    def test_offshell_constraint(self):
        m=BianchiEM(magnetic=.06);y=np.array([.1,.2,-.1,.3,.2,.1,.4,.05]);self.assertGreater(abs(m.constraint(y)),.01);self.assertAlmostEqual(m.constraint_propagation(y),0,places=13)
    def test_independent_derivatives(self):
        m=BianchiEM(magnetic=.06,lam=.3);y=m.initial(q=.4,p=.1,shear=(.02,-.01,-.01));v=m.rhs(0,y);h=1e-5;rho,P,*_=m.sources(y);dr=(m.sources(y+h*v)[0]-m.sources(y-h*v)[0])/(2*h);self.assertAlmostEqual(dr,-y[3:6]@(rho+P),places=9)
    def test_flux_reconstruction(self):
        m=BianchiEM(magnetic=.03);z=m.evolve(m.initial(q=.3,p=.02));L=z['state'][:,:3];q=z['state'][:,6];np.testing.assert_allclose(2*z['electric']*np.exp(m.coupling*q+2*(L[:,1]+L[:,2])),m.electric**2,atol=1e-15);np.testing.assert_allclose(2*z['magnetic']*np.exp(-m.coupling*q+2*(L[:,1]+L[:,2])),m.magnetic**2,atol=1e-15)
    def test_positive_null_energy(self):
        m=BianchiEM(magnetic=.07);rho,P,*_=m.sources(m.initial(q=.1,p=.2));self.assertTrue(np.all(rho+P>=0))
    def test_no_em_scalar_source_when_decoupled(self):
        m=BianchiEM(coupling=0);z=m.evolve(m.initial());np.testing.assert_array_equal(z['state'][:,6:],0)
    def test_invalid_inputs(self):
        for kw in ({'mu':-1},{'coupling':float('nan')},{'electric':2}):
            with self.assertRaises(ValueError): BianchiEM(**kw)
        m=BianchiEM();
        for y in (np.zeros(8),np.zeros(3),np.full(8,np.nan)):
            with self.assertRaises(ValueError): m.evolve(y)
        with self.assertRaises(ValueError):m.initial(shear=(1,0,0))
    def test_tolerance_refinement(self):
        m=BianchiEM(electric=.3,magnetic=.1,mu=2,lam=2);y=m.initial(q=.5,p=.1);a=m.evolve(y,2,rtol=1e-5);b=m.evolve(y,2,rtol=1e-11);self.assertLess(b['max_constraint'],a['max_constraint']/10)
    def test_covariant_crosscheck(self):
        # Independent symbolic tensor engine: substitute a local numerical jet
        # into the unreduced covariant equations, not the reduced RHS equations.
        import sympy as s
        from r11_scalar_action import verify
        t,x,y,z=s.symbols('t x y z',real=True); ph=s.Symbol('ph',real=True)
        A,B,C=[s.Function(n,positive=True)(t) for n in ('A','B','C')];q=s.Function('q',real=True)(t)
        g=s.diag(-1,A*A,B*B,C*C);F=s.zeros(4)
        m=BianchiEM(coupling=1,mu=1,lam=0,electric=.1,magnetic=.05)
        F[0,1]=s.sqrt(4*s.pi)*s.Rational(1,10)*A*s.exp(-q)/(B*C);F[1,0]=-F[0,1]
        F[2,3]=s.sqrt(4*s.pi)*s.Rational(1,20);F[3,2]=-F[2,3]
        chk=verify(g,(t,x,y,z),F,q,ph,s.exp(ph),ph**2/2)
        self.assertEqual(chk['maxwell_residual'],s.zeros(4,1)); self.assertTrue(all(v==0 for v in chk['closure'].values()))
        y0=m.initial(q=.2,p=.07,log_scale=(.1,.2,-.1),shear=(.04,-.03,-.01));rhs=m.rhs(0,y0);sc=np.exp(y0[:3]);H=y0[3:6];dH=rhs[3:6]
        subs={q:y0[6],s.diff(q,t):y0[7],s.diff(q,t,2):rhs[7]}
        for a,b,h,dh in zip((A,B,C),sc,H,dH):subs.update({a:b,s.diff(a,t):b*h,s.diff(a,t,2):b*(dh+h*h)})
        residual=chk['einstein_residual'].subs(subs,simultaneous=True);sr=chk['scalar_residual'].subs(subs,simultaneous=True)
        self.assertLess(max(abs(float(v)) for v in residual),1e-12);self.assertLess(abs(float(sr)),1e-12)
