"""Finite spring-bound mirror benchmark and independent static stress ledger.
Units c=1. The instantaneous spring is a preferred-frame approximation, NOT
local covariant elasticity. Its center-of-energy defect is explicitly tracked.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from r24_enclosure import Mirror, Photon, State, reflect, evolve as free_evolve

@dataclass(frozen=True)
class Spring:
    k: float
    rest: float
    def __post_init__(self):
        if not math.isfinite(self.k) or not 0 <= self.k <= 1e4 or not math.isfinite(self.rest) or not .01 <= self.rest <= 100:
            raise ValueError('unsupported spring')
    def energy(self,L): return .5*self.k*(L-self.rest)**2
    def force(self,L): return self.k*(L-self.rest)

def ledger(z, spring):
    E,P,X=z.ledger(); L=z.right.x-z.left.x
    U=spring.energy(L); mid=(z.left.x+z.right.x)/2
    return E+U,P,(E*X+U*mid)/(E+U)

def evolve(z,spring,end,rtol=1e-10,atol=1e-12,max_step=.05,max_events=1000):
    """One photon or vacuum; events use independent relativistic reflections.
    Integrates the predicted midpoint-localization defect of the spring.
    Rejects contact, superluminal numerical velocities and unsupported ranges.
    """
    from r24_enclosure import validate
    validate(z)
    if len(z.photons)>1 or not isinstance(spring,Spring): raise ValueError('unsupported model')
    if not all(math.isfinite(x) for x in (end,rtol,atol,max_step)) or not z.t<=end<=min(z.t+100,1e5) or not 1e-13<=rtol<=1e-4 or not 1e-15<=atol<=1e-5 or not 1e-5<=max_step<=.5 or type(max_events) is not int or not 1<=max_events<=10000: raise ValueError('unsupported controls')
    m1,m2=z.left.m,z.right.m
    t0=z.t; E0,P0,X0=ledger(z,spring); t=t0
    has=bool(z.photons); s=z.photons[0].s if has else 0; e=z.photons[0].e if has else 0.
    y=np.array([z.left.x,z.right.x,z.left.p,z.right.p,z.photons[0].x if has else 0.,0.])
    samples=[]; events=[]
    def state(t,y):
        return State(Mirror(float(y[0]),float(y[2]),m1),Mirror(float(y[1]),float(y[3]),m2),(Photon(float(y[4]),e,s),) if has else (),float(t))
    def rhs(t,y):
        l,r,p,q,_,_=y; L=r-l; f=spring.force(L); U=spring.energy(L)
        v=p/math.hypot(m1,p); w=q/math.hypot(m2,q)
        return [v,w,f,-f,s,(U-f*L)*(v+w)/2]
    def contact(t,y): return y[1]-y[0]-1e-8
    contact.terminal=True; contact.direction=-1
    def hit(t,y): return y[1]-y[4] if s==1 else y[4]-y[0]
    hit.terminal=True; hit.direction=-1
    def record(t,y):
        zz=state(t,y); E,P,X=ledger(zz,spring)
        if not np.all(np.isfinite(y)) or not math.isfinite(E) or zz.right.x-zz.left.x<=1e-8 or max(abs(zz.left.v),abs(zz.right.v))>=.95: raise ValueError('unsupported evolved state')
        samples.append((t,E,P,X,float(y[5]),zz.right.x-zz.left.x))
    record(t,y)
    pending=has and hit(t,y)==0
    while True:
        # Process endpoint hits, including t=end, once. Event snap is bounded.
        if pending:
            if len(events)>=max_events: raise ValueError('event budget exceeded')
            b=state(t,y).right if s==1 else state(t,y).left
            c,d=reflect(b,Photon(b.x,e,s)); y[4]=b.x; y[3 if s==1 else 2]=c.p
            events.append((float(t),s,e,d.e)); e,s=d.e,d.s; record(t,y); pending=False
        if t>=end: break
        sol=solve_ivp(rhs,(t,end),y,rtol=rtol,atol=atol,max_step=max_step,method='DOP853',events=[contact,hit] if has else [contact])
        if not sol.success or sol.t_events[0].size: raise ValueError('integration failure or wall contact')
        for ti,yi in zip(sol.t[1:],sol.y.T[1:]): record(ti,yi)
        nt=float(sol.t[-1]); y=sol.y[:,-1].copy()
        if nt<=t: raise ValueError('unresolved event')
        t=nt
        pending=has and bool(sol.t_events[1].size)
        if pending and abs(hit(t,y))>1e-10: raise ValueError('unresolved collision')
    final=state(t,y); validate(final)
    a=np.asarray(samples); residual=a[:,3]-X0-(a[:,0]-t0)*P0/E0
    return dict(state=final,events=events,max_energy_error=float(np.max(abs(a[:,1]-E0))),max_momentum_error=float(np.max(abs(a[:,2]-P0))),max_center_defect=float(np.max(abs(residual))),max_corrected_center_error=float(np.max(abs(residual-a[:,4]/E0))),min_length=float(a[:,5].min()),max_length=float(a[:,5].max()),samples=a)

def equilibrium(spring,J):
    """Adiabatic standing radiation U=J/L, force J/L^2; static only."""
    if not isinstance(spring,Spring) or spring.k<=0 or not math.isfinite(J) or not 0<=J<=1e6: raise ValueError('unsupported equilibrium')
    if J==0: return spring.rest
    hi=spring.rest+J/(spring.k*spring.rest**2)+1
    if not math.isfinite(hi): raise ValueError('unsupported equilibrium range')
    return brentq(lambda L:spring.force(L)-J/L**2,spring.rest,hi,xtol=1e-13)

def boost_static(E,S,v):
    """Integrated stationary T00,T11,T01=0, frame velocity +v.
    Volume contraction included; returns energy and momentum, not a local tensor.
    """
    if not all(math.isfinite(x) for x in (E,S,v)) or E<0 or abs(S)>E or abs(v)>=1: raise ValueError('unsupported static sector')
    gamma=1/math.sqrt((1-v)*(1+v))
    return gamma*(E+v*v*S),-gamma*v*(E+S)

def static_cavity(spring,J,wall_energy,v):
    """Static stress ledger: radiation + idealized tension-bearing support.
    wall_energy includes rest energy, not elastic energy; enforce integrated
    dominant energy inequality for the support (not a local material proof).
    """
    L=equilibrium(spring,J); U=J/L; elastic=spring.energy(L); S=-spring.force(L)*L
    if not math.isfinite(wall_energy) or wall_energy<=0: raise ValueError('invalid support energy')
    mat=wall_energy+elastic
    r=boost_static(U,U,v); w=boost_static(mat,S,v)
    expected=boost_static(U+mat,0,v)
    return dict(length=L,radiation=U,elastic=elastic,support_energy=mat,stress=S,stress_residual=U+S,energy=r[0]+w[0],momentum=r[1]+w[1],energy_error=r[0]+w[0]-expected[0],momentum_error=r[1]+w[1]-expected[1],radiation_only_momentum_error=r[1]-boost_static(U,0,v)[1],rest_energy=U+mat)

class BoundTests(unittest.TestCase):
    def z(self,ph=True,p=0): return State(Mirror(-1,p,10),Mirror(1,0,10),(Photon(0,.3,1),) if ph else ())
    def test_free_limit(self):
        z=self.z(); a=evolve(z,Spring(0,2),8); b=free_evolve(z,8)
        self.assertAlmostEqual(a['state'].left.p,b['state'].left.p,places=10); self.assertAlmostEqual(a['state'].photons[0].x,b['state'].photons[0].x,places=10)
    def test_energy(self):
        a=evolve(self.z(),Spring(2,2),15); self.assertGreater(len(a['events']),5); self.assertLess(a['max_energy_error'],1e-10); self.assertLess(a['max_momentum_error'],1e-12)
    def test_bound(self):
        a=evolve(self.z(),Spring(2,2),15); self.assertLess(a['max_length'],2.5); self.assertGreater(a['min_length'],1.5)
    def test_defect(self):
        a=evolve(self.z(),Spring(2,2),10); self.assertGreater(a['max_center_defect'],1e-7); self.assertLess(a['max_corrected_center_error'],1e-10)
    def test_zero_momentum(self):
        a=evolve(self.z(p=-.3),Spring(2,2),10); self.assertLess(a['max_momentum_error'],1e-12); self.assertGreater(a['max_center_defect'],1e-8)
    def test_symmetric_vacuum(self):
        z=State(Mirror(-1,.1,10),Mirror(1,-.1,10),()); a=evolve(z,Spring(2,1.8),5); self.assertLess(a['max_center_defect'],1e-12); self.assertLess(a['max_energy_error'],1e-10)
    def test_vacuum_equilibrium(self):
        z=self.z(False); a=evolve(z,Spring(2,2),5); self.assertEqual(a['state'].left,z.left)
    def test_small_oscillation(self):
        z=State(Mirror(-1.00001,0,10),Mirror(1.00001,0,10),()); a=evolve(z,Spring(2,2),3); L=a['state'].right.x-a['state'].left.x; self.assertAlmostEqual(L,2+.00002*math.cos(math.sqrt(.4)*3),places=11)
    def test_endpoint(self):
        a=evolve(self.z(),Spring(2,2),1); self.assertEqual(len(a['events']),1); self.assertEqual(a['state'].photons[0].s,-1)
    def test_near_boundary_no_premature_hit(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(1-1e-11,.2,1),)); self.assertEqual(len(evolve(z,Spring(2,2),0)['events']),0)
    def test_initial_hit(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(1,.2,1),)); self.assertEqual(len(evolve(z,Spring(2,2),0)['events']),1)
    def test_contact(self):
        z=State(Mirror(-1,2,1),Mirror(1,-2,1),()); self.assertRaises(ValueError,evolve,z,Spring(0,2),2)
    def test_budget(self): self.assertRaises(ValueError,evolve,self.z(),Spring(2,2),10,max_events=1)
    def test_controls(self):
        for k in (-1,float('nan')): self.assertRaises(ValueError,Spring,k,2)
        self.assertRaises(ValueError,evolve,self.z(),Spring(2,2),1,max_step=0)
    def test_static_equilibrium(self):
        sp=Spring(3,2); L=equilibrium(sp,.8); self.assertAlmostEqual(sp.force(L),.8/L**2,places=12); self.assertGreater(L,2)
    def test_static_stress(self):
        for v in [-.8,0,.7]:
            a=static_cavity(Spring(3,2),.8,20,v); self.assertAlmostEqual(a['stress_residual'],0,places=12); self.assertAlmostEqual(a['momentum_error'],0,places=12); self.assertAlmostEqual(a['energy_error'],0,places=12)
    def test_radiation_only(self):
        a=static_cavity(Spring(3,2),.8,20,.6); self.assertGreater(abs(a['radiation_only_momentum_error']),.1)
    def test_support_reject(self): self.assertRaises(ValueError,static_cavity,Spring(3,2),.8,.001,.6)
    def test_zero_radiation(self): self.assertEqual(static_cavity(Spring(3,2),0,20,.6)['length'],2)
    def test_static_invariant(self):
        a=static_cavity(Spring(3,2),.8,20,.9); self.assertAlmostEqual(a['energy']**2-a['momentum']**2,a['rest_energy']**2,places=10)
