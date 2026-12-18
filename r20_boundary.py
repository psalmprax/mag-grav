"""Finite-interval, two-polarization scalar-Maxwell model, c=1, unit transverse area.
Nodal trapezoidal masses, edge gradient energy, characteristic damping ports.
Static material coefficients are prescribed, not dynamical matter. No gravity.
Energy leaving a boundary is recorded, never interpreted as isolated thrust.
"""
from dataclasses import dataclass
import math, unittest
import numpy as np
from scipy.integrate import solve_ivp

@dataclass(frozen=True)
class BoundaryEM:
    n: int=128 # number of intervals
    length: float=8.
    coupling: float=1.
    mu: float=.5
    lam: float=0.
    absorption: float=1.
    base: tuple=() # n+1 positive nodal coupling coefficients
    def __post_init__(self):
        if type(self.n) is not int or not 8<=self.n<=4096: raise ValueError('unsupported grid')
        if not np.isfinite([self.length,self.coupling,self.mu,self.lam,self.absorption]).all() or not .1<=self.length<=100 or abs(self.coupling)>10 or not 0<=self.mu<=20 or not 0<=self.lam<=20 or not 0<=self.absorption<=1: raise ValueError('unsupported parameters')
        if len(self.base):
            b=np.asarray(self.base,float)
            if b.shape!=(self.n+1,) or not np.isfinite(b).all() or np.min(b)<.01 or np.max(b)>100: raise ValueError('invalid background')
            object.__setattr__(self,'base',tuple(b))
    @property
    def h(self): return self.length/self.n
    @property
    def x(self): return np.linspace(0,self.length,self.n+1)
    @property
    def w(self):
        w=np.full(self.n+1,self.h); w[[0,-1]]*=.5; return w
    def initial(self,q=0.,p=0.,ay=0.,dy=0.,az=0.,dz=0.):
        y=np.concatenate([np.broadcast_to(v,(self.n+1,)) for v in (q,p,ay,dy,az,dz)]).astype(float); self.parts(y); return y
    def parts(self,y):
        y=np.asarray(y,float)
        if y.shape!=(6*(self.n+1),) or not np.isfinite(y).all() or np.max(abs(y))>1e6: raise ValueError('invalid state')
        q,p,ay,dy,az,dz=y.reshape(6,-1); a=np.stack([ay,az]); d=np.stack([dy,dz]); e=self.coupling*q
        if np.max(abs(e))>30: raise ValueError('unsupported exponent')
        b=np.asarray(self.base) if len(self.base) else np.ones(self.n+1)
        f=b*np.exp(e); fe=np.sqrt(f[:-1]*f[1:]); Q=np.diff(q)/self.h; B=np.diff(a,axis=1)/self.h
        return q,p,a,d,f,fe,Q,B
    def div(self,flux):
        return np.diff(np.pad(flux,[(0,0)]*(flux.ndim-1)+[(1,1)]),axis=-1)/self.w
    def nodal_energy(self,y):
        q,p,a,d,f,fe,Q,B=self.parts(y)
        scalar=self.w*(.5*(p*p+self.mu**2*q*q)+.25*self.lam*q**4)
        em=self.w*.5*np.sum(d*d/f,axis=0)
        es=self.h*.5*Q**2; ee=self.h*.5*fe*np.sum(B*B,axis=0)
        scalar[:-1]+=es/2;scalar[1:]+=es/2;em[:-1]+=ee/2;em[1:]+=ee/2
        return scalar,em
    def energy(self,y): return np.array([np.sum(v) for v in self.nodal_energy(y)])
    def ports(self,y):
        q,p,a,d,f,fe,Q,B=self.parts(y); ix=[0,-1]
        return self.absorption*np.stack([p[ix]**2,np.sum(d[:,ix]**2/f[ix],axis=0)]) # scalar, EM x left,right
    def rhs(self,t,y):
        q,p,a,d,f,fe,Q,B=self.parts(y); w=self.w; g=self.coupling
        mag=fe*np.sum(B*B,axis=0); share=np.pad(mag,(0,1))+np.pad(mag,(1,0))
        dp=self.div(Q)-self.mu**2*q-self.lam*q**3+g*np.sum(d*d/f,axis=0)/2-g*self.h*share/(4*w)
        dd=self.div(fe*B); ad=d/f; ix=[0,-1]
        dp[ix]-=self.absorption*p[ix]/w[ix]; dd[:,ix]-=self.absorption*d[:,ix]/w[ix]
        return np.concatenate([p,dp,ad[0],dd[0],ad[1],dd[1]])
    def cut_flux(self,y):
        """Rightward energy flow through each edge, exact semidiscrete total ledger.
        Includes the edge coupling's time derivative split between adjacent nodes.
        """
        q,p,a,d,f,fe,Q,B=self.parts(y); ad=d/f; mag=fe*np.sum(B*B,axis=0)
        return -.5*(p[:-1]+p[1:])*Q-.5*fe*np.sum((ad[:,:-1]+ad[:,1:])*B,axis=0)+self.coupling*self.h*mag*(p[:-1]-p[1:])/8
    def momentum_terms(self,y):
        """Continuum momentum diagnostic, approximated with nodal derivatives.
        Returns P, outward stress flux left/right, and explicit background force.
        A fixed spatial base is an external momentum reservoir, not a closed body.
        """
        q,p,a,d,f,fe,Q,B=self.parts(y)
        qx=np.gradient(q,self.h,edge_order=2); ax=np.gradient(a,self.h,axis=1,edge_order=2)
        em_e=np.sum(d*d/f,axis=0); em_b=f*np.sum(ax*ax,axis=0)
        pressure=.5*(p*p+qx*qx+em_e+em_b)-.5*self.mu**2*q*q-.25*self.lam*q**4
        P=-self.w@(p*qx+np.sum(d*ax,axis=0))
        slope=np.gradient(np.log(self.base),self.h,edge_order=2) if len(self.base) and min(self.base)!=max(self.base) else np.zeros_like(q)
        force=self.w@(.5*slope*(em_e-em_b))
        return float(P),float(-pressure[0]),float(pressure[-1]),float(force)
    def evolve(self,y,t_end=1.,rtol=1e-10,samples=101,cut=None):
        self.parts(y)
        if not np.isfinite([t_end,rtol]).all() or not 0<t_end<=30 or not 1e-13<=rtol<=1e-5 or type(samples) is not int or not 2<=samples<=2001 or t_end/self.h>5000: raise ValueError('unsupported time/grid')
        if cut is not None and (type(cut) is not int or not 0<=cut<self.n): raise ValueError('invalid cut')
        size=len(y); extra=8 if cut is not None else 7
        def rhs(t,z):
            s=z[:size]; port=self.ports(s).ravel(); terms=self.momentum_terms(s)[1:]; return np.r_[self.rhs(t,s),port,terms,self.cut_flux(s)[cut]] if cut is not None else np.r_[self.rhs(t,s),port,terms]
        sol=solve_ivp(rhs,(0,t_end),np.r_[y,np.zeros(extra)],method='DOP853',rtol=rtol,atol=.01*rtol,max_step=.4*self.h,t_eval=np.linspace(0,t_end,samples))
        if not sol.success: raise RuntimeError(sol.message)
        states=sol.y[:size].T; energy=np.array([self.energy(s) for s in states]); escaped=sol.y[size:size+4].T.reshape(-1,2,2); total=energy.sum(axis=1)+escaped.sum(axis=(1,2)); out=dict(time=sol.t,state=states,energy=energy,escaped=escaped,balance_error=float(np.max(abs(total-total[0]))))
        momentum=np.array([self.momentum_terms(s)[0] for s in states]); transfers=sol.y[size+4:size+7].T
        ledger=momentum+transfers[:,0]+transfers[:,1]-transfers[:,2]
        out.update(momentum=momentum,momentum_transfers=transfers,momentum_error=float(np.max(abs(ledger-ledger[0]))))
        if cut is not None:
            local=np.array([sum(v[:cut+1].sum() for v in self.nodal_energy(s)) for s in states]); ledger=local+escaped[:,:,0].sum(axis=1)+sol.y[-1];out.update(cut_energy=local,cut_integral=sol.y[-1],cut_error=float(np.max(abs(ledger-ledger[0]))))
        return out

def pulse(m,center=2.,width=.4):
    u=(m.x-center)/width; a=np.exp(-u*u); deriv=-2*u*a/width
    f=np.asarray(m.base) if len(m.base) else 1.
    return m.initial(ay=a,dy=-f*deriv)

class Tests(unittest.TestCase):
    def test_vacuum(self):
        m=BoundaryEM(32);r=m.evolve(m.initial());np.testing.assert_array_equal(r['state'],0);self.assertEqual(r['balance_error'],0)
    def test_reflecting(self):
        m=BoundaryEM(80,absorption=0);r=m.evolve(pulse(m),2);self.assertLess(r['balance_error'],1e-9);np.testing.assert_array_equal(r['escaped'],0)
    def test_ports(self):
        m=BoundaryEM(80);r=m.evolve(pulse(m,center=6),4);self.assertLess(r['balance_error'],1e-8);self.assertGreater(r['escaped'][-1,1,1],.95*r['energy'][0,1])
    def test_left_right_symmetry(self):
        m=BoundaryEM(64);y=pulse(m,center=6);z=y.reshape(6,-1)[:,::-1].ravel();a=m.evolve(y,3);b=m.evolve(z,3);np.testing.assert_allclose(a['escaped'],b['escaped'][:,:,::-1],atol=1e-10)
    def test_two_polarizations(self):
        m=BoundaryEM(64);y=pulse(m);z=y.reshape(6,-1).copy();z[[2,3,4,5]]=z[[4,5,2,3]];a=m.evolve(y);b=m.evolve(z.ravel());np.testing.assert_allclose(a['energy'],b['energy'],atol=1e-11)
    def test_coupled_cut(self):
        m=BoundaryEM(80,coupling=2,lam=.4);y=m.initial(q=.2*np.sin(m.x),p=.1*np.cos(m.x),ay=np.sin(m.x),dy=.1,az=.1*np.cos(m.x),dz=.2);r=m.evolve(y,.5,cut=35);self.assertLess(r['balance_error'],1e-8);self.assertLess(r['cut_error'],1e-8)
    def test_material_cut(self):
        n=80;m=BoundaryEM(n,base=tuple(np.linspace(1,3,n+1)));r=m.evolve(pulse(m),2,cut=40);self.assertLess(r['balance_error'],1e-8);self.assertLess(r['cut_error'],1e-8)
    def test_energy_derivative(self):
        m=BoundaryEM(32,base=tuple(np.linspace(1,2,33)));y=m.initial(q=.1*np.sin(m.x),p=.2,ay=np.cos(m.x),dy=.3,az=.3*np.sin(m.x),dz=.2);v=m.rhs(0,y);eps=1e-6;rate=(m.energy(y+eps*v).sum()-m.energy(y-eps*v).sum())/(2*eps);self.assertAlmostEqual(rate,-m.ports(y).sum(),places=7)
    def test_decoupled(self):
        m=BoundaryEM(64,coupling=0);r=m.evolve(pulse(m));np.testing.assert_array_equal(r['energy'][:,0],0)
    def test_positive(self):
        m=BoundaryEM(32);self.assertTrue(np.all(m.energy(m.initial(q=.2,p=.1,ay=np.sin(m.x),dz=.3))>0))
    def test_invalid(self):
        for kw in ({'n':True},{'n':5},{'base':(1,2)},{'absorption':-1},{'mu':-1}):
            with self.assertRaises(ValueError): BoundaryEM(**kw)
    def test_invalid_cut(self):
        m=BoundaryEM(32)
        with self.assertRaises(ValueError): m.evolve(m.initial(),cut=32)
    def test_scalar_port(self):
        m=BoundaryEM(128,mu=0);u=(m.x-6)/.4;q=np.exp(-u*u);r=m.evolve(m.initial(q=q,p=2*u*q/.4),4);self.assertGreater(r['escaped'][-1,0,1],.98*r['energy'][0,0]);self.assertLess(r['balance_error'],1e-8)
    def test_refinement(self):
        errs=[]
        for n in (80,160,320):
            m=BoundaryEM(n,coupling=0);r=m.evolve(pulse(m),.6);a=r['state'][-1].reshape(6,-1)[2];ref=np.exp(-((m.x-2.6)/.4)**2);mask=(m.x>.7)&(m.x<5);errs.append(np.max(abs(a[mask]-ref[mask])))
        self.assertGreater(errs[0]/errs[1],3.5);self.assertGreater(errs[1]/errs[2],3.5)
    def test_outgoing_momentum_refinement(self):
        errors=[]
        for n in (80,160,320):
            m=BoundaryEM(n,coupling=0);r=m.evolve(pulse(m,center=6),4);errors.append(r['momentum_error'])
            self.assertGreater(r['momentum_transfers'][-1,1],.9*r['momentum'][0])
        self.assertGreater(errors[0]/errors[1],3.5);self.assertGreater(errors[1]/errors[2],3.5)
    def test_background_momentum_refinement(self):
        errors=[]
        for n in (80,160,320):
            x=np.linspace(0,8,n+1);m=BoundaryEM(n,coupling=0,base=tuple(2+np.tanh((x-4)/.6)));r=m.evolve(pulse(m),4);errors.append(r['momentum_error'])
        self.assertGreater(errors[0]/errors[1],3.5);self.assertGreater(errors[1]/errors[2],3.5)
        transfer=r['momentum_transfers']; self.assertGreater(abs(transfer[-1,2]),.02)
        missing=r['momentum']+transfer[:,0]+transfer[:,1];self.assertGreater(np.max(abs(missing-missing[0])),r['momentum_error']*3)
    def test_constant_background_no_force(self):
        m=BoundaryEM(32,base=(2.,)*33);self.assertEqual(m.momentum_terms(pulse(m))[3],0.)
    def test_exact_local_power(self):
        m=BoundaryEM(32,base=tuple(np.linspace(1,2,33)));y=m.initial(q=.1*np.sin(m.x),p=.2*np.cos(m.x),ay=np.cos(m.x),dy=.3,az=.3*np.sin(m.x),dz=.2);v=m.rhs(0,y);eps=1e-6
        de=(np.sum(m.nodal_energy(y+eps*v),axis=0)-np.sum(m.nodal_energy(y-eps*v),axis=0))/(2*eps)
        ports=m.ports(y).sum(axis=0);fl=m.cut_flux(y);target=-np.diff(np.r_[-ports[0],fl,ports[1]])
        np.testing.assert_allclose(de,target,atol=1e-8,rtol=1e-7)
