"""Hamiltonian scalar-Maxwell dynamics on periodic 1D flat space (normalized units).
A single transverse vector potential a=A_y, q real scalar, p=q_t, d=f*a_t.
No gravity, charged matter, or vehicle included. Periodicity is a model boundary,
not a physical enclosure. Lattice conserves semidiscrete energy, not continuous
translation momentum. All coupling values are illustrative.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import solve_ivp

@dataclass(frozen=True)
class ScalarEM:
    n: int=64
    length: float=2*math.pi
    coupling: float=1.
    mu: float=.5
    lam: float=0.
    def __post_init__(self):
        if isinstance(self.n,bool) or not isinstance(self.n,(int,np.integer)) or not 8<=self.n<=4096: raise ValueError('8 <= integer n <= 4096 required')
        if not np.isfinite([self.length,self.coupling,self.mu,self.lam]).all() or not 1e-3<=self.length<=1e3 or abs(self.coupling)>10 or not 0<=self.mu<=100 or not 0<=self.lam<=100: raise ValueError('unsupported model parameters')
    @property
    def h(self): return self.length/self.n
    @property
    def x(self): return self.h*np.arange(self.n)
    def forward(self,u): return (np.roll(u,-1)-u)/self.h
    def div(self,u): return (u-np.roll(u,1))/self.h
    def split(self,y):
        y=np.asarray(y,dtype=float)
        if y.shape!=(4*self.n,) or not np.isfinite(y).all() or np.max(abs(y))>1e6: raise ValueError('invalid or unsupported state')
        return y.reshape(4,self.n)
    def parts(self,y):
        q,p,a,d=self.split(y); g=self.coupling; qe=g*q; edge=.5*(qe+np.roll(qe,-1))
        if np.max(abs(qe))>40: raise ValueError('coupling outside supported exponent range')
        return q,p,a,d,np.exp(qe),np.exp(edge),self.forward(q),self.forward(a)
    def energy(self,y):
        q,p,a,d,f,fe,Q,B=self.parts(y)
        scalar=self.h*np.sum(.5*(p*p+Q*Q+self.mu**2*q*q)+.25*self.lam*q**4)
        em=self.h*np.sum(.5*(d*d/f+fe*B*B))
        return float(scalar),float(em)
    def rhs(self,t,y):
        q,p,a,d,f,fe,Q,B=self.parts(y); g=self.coupling; w=fe*B*B
        return np.concatenate([p,self.div(Q)-self.mu**2*q-self.lam*q**3+g*d*d/(2*f)-g*(w+np.roll(w,1))/4,d/f,self.div(fe*B)])
    def exchange(self,y):
        """Instantaneous scalar gain = negative EM gain (semidiscrete)."""
        q,p,a,d,f,fe,Q,B=self.parts(y); w=fe*B*B
        return float(self.h*self.coupling*np.sum(p*(d*d/(2*f)-(w+np.roll(w,1))/4)))
    def continuum_momentum_estimate(self,y):
        """Centered approximation to -integral(p*q_x+d*a_x); not a lattice invariant."""
        q,p,a,d=self.split(y)
        return float(-.5*np.sum(p*(np.roll(q,-1)-np.roll(q,1))+d*(np.roll(a,-1)-np.roll(a,1))))
    def initial(self, q=0., p=0., a=0., d=0.):
        return np.concatenate([np.broadcast_to(v,(self.n,)) for v in (q,p,a,d)]).astype(float)
    def evolve(self,y,t_end=1.,rtol=1e-10,samples=51):
        self.parts(y)
        if not np.isfinite([t_end,rtol]).all() or not 0<t_end<=100 or not 1e-13<=rtol<=1e-4 or not isinstance(samples,int) or not 2<=samples<=2001: raise ValueError('unsupported integration parameters')
        # Conservative workload guard; adaptive integrator does not certify global errors.
        if t_end/self.h>5000: raise ValueError('unsupported time/grid workload')
        sol=solve_ivp(self.rhs,(0,t_end),np.asarray(y,float),method='DOP853',rtol=rtol,atol=rtol*.01,t_eval=np.linspace(0,t_end,samples),max_step=.5*self.h)
        if not sol.success: raise RuntimeError(sol.message)
        energies=np.array([self.energy(s) for s in sol.y.T]); total=energies.sum(axis=1)
        momentum=np.array([self.continuum_momentum_estimate(s) for s in sol.y.T])
        return dict(momentum=momentum,momentum_estimate_drift=float(np.max(abs(momentum-momentum[0]))),time=sol.t,state=sol.y.T,scalar=energies[:,0],em=energies[:,1],total=total,energy_error=float(np.max(abs(total-total[0]))),displacement_error=float(np.max(abs(sol.y[3*self.n:,:].sum(axis=0)*self.h-np.sum(y[3*self.n:])*self.h))))

def homogeneous_exact(g,d,t):
    """q(0)=p(0)=a(0)=0, constant d, mu=lam=0; normalized units."""
    if g==0: return 0.,0.,d*t
    u=g*d*t/2
    return 2/g*math.log1p(2*math.sinh(u/2)**2),d*math.tanh(u),2/g*math.tanh(u)

class Tests(unittest.TestCase):
    def test_vacuum(self):
        m=ScalarEM(); r=m.evolve(m.initial()); np.testing.assert_array_equal(r['state'],0)
    def test_homogeneous_exact(self):
        for g in (-1.,0.,1.,2.):
            m=ScalarEM(16,coupling=g,mu=0); d=.7;t=1.3; r=m.evolve(m.initial(d=d),t)
            q,p,a=homogeneous_exact(g,d,t)
            np.testing.assert_allclose(r['state'][-1].reshape(4,m.n),np.broadcast_to(np.array([q,p,a,d])[:,None],(4,m.n)),atol=2e-10)
    def test_free_wave(self):
        m=ScalarEM(80,coupling=0); t=.8; y=m.initial(a=np.cos(m.x)); w=2*np.sin(m.h/2)/m.h
        z=m.evolve(y,t)['state'][-1].reshape(4,m.n)
        np.testing.assert_allclose(z[2],np.cos(m.x)*np.cos(w*t),atol=2e-10)
        np.testing.assert_allclose(z[3],-w*np.cos(m.x)*np.sin(w*t),atol=2e-10)
    def test_free_scalar_mass(self):
        m=ScalarEM(64,coupling=0,mu=2);t=.8;w=np.hypot(2*np.sin(m.h/2)/m.h,2)
        z=m.evolve(m.initial(q=np.sin(m.x)),t)['state'][-1].reshape(4,m.n)
        np.testing.assert_allclose(z[0],np.sin(m.x)*np.cos(w*t),atol=2e-10)
    def test_exchange_energy(self):
        m=ScalarEM(64,coupling=1.5,mu=.5,lam=.2);r=m.evolve(m.initial(a=.5*np.cos(m.x),d=.4*np.sin(2*m.x)),2)
        self.assertGreater(r['scalar'][-1],1e-3);self.assertLess(r['energy_error'],1e-8);self.assertLess(r['displacement_error'],1e-10)
        self.assertAlmostEqual(r['scalar'][-1]-r['scalar'][0],r['em'][0]-r['em'][-1],places=8)
    def test_hamiltonian_derivative(self):
        m=ScalarEM(16,mu=.8,lam=.3,coupling=-.7);rng=np.random.default_rng(42);y=rng.normal(0,.15,4*m.n); rhs=m.rhs(0,y).reshape(4,m.n)
        # Independently differentiate the Hamiltonian, with canonical dx weights.
        grad=[];eps=1e-6
        for i in range(len(y)):
            delta=np.zeros_like(y);delta[i]=eps
            grad.append((sum(m.energy(y+delta))-sum(m.energy(y-delta)))/(2*eps*m.h))
        Q,P,A,D=np.array(grad).reshape(4,m.n)
        np.testing.assert_allclose(rhs,[P,-Q,D,-A],atol=2e-9)
    def test_exchange_derivative(self):
        m=ScalarEM(32,lam=.7);y=m.initial(q=.2*np.sin(m.x),p=.3*np.cos(m.x),a=.5*np.sin(m.x),d=.4*np.cos(m.x));v=m.rhs(0,y);eps=1e-6
        derivative=(np.array(m.energy(y+eps*v))-m.energy(y-eps*v))/(2*eps)
        np.testing.assert_allclose(derivative,[m.exchange(y),-m.exchange(y)],atol=1e-8)
    def test_shift(self):
        m=ScalarEM(32);y=m.initial(q=.2*np.sin(m.x),a=.5*np.cos(m.x),d=.3)
        b=np.roll(y.reshape(4,m.n),3,axis=1).ravel(); np.testing.assert_array_equal(m.rhs(0,b).reshape(4,m.n),np.roll(m.rhs(0,y).reshape(4,m.n),3,axis=1))
    def test_gauge_shift(self):
        m=ScalarEM(); y=m.initial(q=.1*np.sin(m.x),a=.5*np.cos(m.x),d=.3);z=y.copy();z[2*m.n:3*m.n]+=1
        np.testing.assert_allclose(m.rhs(0,z),m.rhs(0,y),atol=2e-13);np.testing.assert_allclose(m.energy(y),m.energy(z),atol=1e-14)
    def test_scalar_sign(self):
        a=ScalarEM(32,coupling=1);b=ScalarEM(32,coupling=-1);y=a.initial(q=.1*np.sin(a.x),p=.2,a=.2*np.cos(a.x),d=.3);z=y.copy();z[:2*a.n]*=-1
        v=a.rhs(0,y);v[:2*a.n]*=-1;np.testing.assert_array_equal(v,b.rhs(0,z))
    def test_convergence(self):
        errs=[]
        for n in (32,64,128):
            m=ScalarEM(n,coupling=0);z=m.evolve(m.initial(a=np.cos(m.x)),.9)['state'][-1].reshape(4,n)[2];errs.append(np.max(abs(z-np.cos(m.x)*np.cos(.9))))
        self.assertGreater(errs[0]/errs[1],3.9);self.assertGreater(errs[1]/errs[2],3.9)
    def test_positive_energy(self):
        m=ScalarEM(16,coupling=-2,mu=1,lam=2);self.assertTrue(all(v>0 for v in m.energy(m.initial(q=.2,p=.3,a=np.sin(m.x),d=.4))))
    def test_invalid_parameters(self):
        for kwargs in ({'n':7},{'n':8.5},{'length':0},{'mu':-1},{'lam':-1},{'coupling':float('inf')}):
            with self.assertRaises(ValueError): ScalarEM(**kwargs)
    def test_invalid_state(self):
        m=ScalarEM(coupling=10)
        for y in (np.zeros(2),m.initial(q=5),m.initial(q=float('nan'))):
            with self.assertRaises(ValueError): m.evolve(y)
    def test_invalid_time(self):
        m=ScalarEM();y=m.initial()
        for kwargs in ({'t_end':0},{'rtol':0},{'samples':1}):
            with self.assertRaises(ValueError): m.evolve(y,**kwargs)

    def test_coupled_spatial_refinement(self):
        def result(n):
            m=ScalarEM(n,coupling=1.5,mu=.5,lam=.2)
            y=m.initial(q=.1*np.cos(m.x),p=.03*np.sin(2*m.x),a=.5*np.cos(m.x+.4),d=.4*np.sin(2*m.x+.2))
            r=m.evolve(y,1.1);return r['state'][-1].reshape(4,n),r['momentum_estimate_drift']
        a,pa=result(32);b,pb=result(64);c,pc=result(128)
        ea=np.max(abs(a-b[:,::2]));eb=np.max(abs(b-c[:,::2]))
        self.assertGreater(ea/eb,3.5);self.assertGreater(pa/pb,3.5);self.assertGreater(pb/pc,3.5)
    def test_constant_displacement(self):
        m=ScalarEM(32);y=m.initial(q=.1*np.sin(m.x),a=.3*np.sin(m.x),d=.5+.3*np.cos(m.x));v=m.rhs(0,y)
        self.assertAlmostEqual(float(np.sum(v[3*m.n:])),0,places=13)
    def test_no_scalar_source_when_decoupled(self):
        m=ScalarEM(32,coupling=0);r=m.evolve(m.initial(a=np.cos(m.x),d=np.sin(2*m.x)))
        np.testing.assert_array_equal(r['scalar'],0)
