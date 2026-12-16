"""Finite 1D freely recoiling two-mirror cavity, exact event kinematics (c=1).
Point mirrors, incoherent photons, no binding, no gravity. Stop at wall contact.
Unlike the periodic canonical ledger, each mirror momentum evolves independently.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np

@dataclass(frozen=True)
class Mirror:
    x: float
    p: float
    m: float
    @property
    def energy(self): return math.hypot(self.m,self.p)
    @property
    def v(self): return self.p/self.energy

@dataclass(frozen=True)
class Photon:
    x: float
    e: float
    s: int

@dataclass(frozen=True)
class State:
    left: Mirror
    right: Mirror
    photons: tuple
    t: float=0.
    def ledger(self):
        bodies=(self.left,self.right)
        E=math.fsum([b.energy for b in bodies]+[q.e for q in self.photons])
        P=math.fsum([b.p for b in bodies]+[q.s*q.e for q in self.photons])
        X=math.fsum([b.energy*b.x for b in bodies]+[q.e*q.x for q in self.photons])/E
        return E,P,X

def reflect(b,q):
    """Elastic on-shell scattering at a common position, via light-cone components."""
    if q.s not in (-1,1) or not math.isfinite(q.e) or q.e<=0 or not math.isfinite(b.m) or b.m<=0 or not math.isfinite(b.p): raise ValueError('invalid scattering')
    W=b.energy; sp=q.s*b.p
    # Stable W +/- sp, including moving mirrors.
    large=W+abs(sp); small=b.m*(b.m/large)
    plus,minus=(large,small) if sp>=0 else (small,large)
    e=q.e*(minus/(plus+2*q.e))
    p=b.p+q.s*(q.e+e)
    if not math.isfinite(e) or e<=0 or not math.isfinite(p): raise ValueError('unsupported scattering range')
    return Mirror(b.x,p,b.m),Photon(b.x,e,-q.s)

def validate(z):
    if not isinstance(z,State) or not isinstance(z.photons,tuple) or len(z.photons)>64: raise ValueError('invalid state')
    if not math.isfinite(z.t) or not 0<=z.t<=1e5: raise ValueError('unsupported time')
    for b in (z.left,z.right):
        if not isinstance(b,Mirror) or not all(math.isfinite(v) for v in (b.x,b.p,b.m)) or not 1e-6<=b.m<=1e6 or abs(b.p)>1e8 or abs(b.x)>1e6 or abs(b.v)>=1-1e-10: raise ValueError('unsupported mirror')
    if z.right.x-z.left.x<=1e-9: raise ValueError('wall contact')
    for q in z.photons:
        if not isinstance(q,Photon) or type(q.s) is not int or q.s not in (-1,1) or not math.isfinite(q.x) or not math.isfinite(q.e) or not 1e-12<=q.e<=1e8 or not z.left.x<=q.x<=z.right.x: raise ValueError('unsupported photon')
    return z

def drift(z,dt):
    def move(b): return Mirror(b.x+dt*b.v,b.p,b.m)
    return State(move(z.left),move(z.right),tuple(Photon(q.x+dt*q.s,q.e,q.s) for q in z.photons),z.t+dt)

def evolve(z,t_end,max_events=10000):
    validate(z)
    if not math.isfinite(t_end) or not z.t<=t_end<=1e5 or type(max_events) is not int or not 1<=max_events<=100000: raise ValueError('unsupported controls')
    history=[z]; events=[]; E,P,X=z.ledger(); t0=z.t
    error=np.zeros(3)
    while True:
        rem=t_end-z.t; l,r=z.left,z.right
        contact=(r.x-l.x)/(l.v-r.v) if l.v>r.v else math.inf
        hits=[((r.x-q.x)/(1-r.v) if q.s==1 else (q.x-l.x)/(1+l.v),i) for i,q in enumerate(z.photons)]
        hit,i=min(hits,default=(math.inf,-1))
        tol=64*math.ulp(max(1.,abs(z.t),abs(t_end)))
        if contact<=min(rem,hit)+tol: raise ValueError('wall contact before target; binding/collision not modelled')
        if hit>rem:
            if rem>0:
                z=validate(drift(z,rem)); history.append(z)
            break
        if len(events)>=max_events: raise ValueError('event budget exceeded')
        # Simultaneous hits on one mirror require a multi-body collision law.
        side=z.photons[i].s
        if any(j!=i and abs(h-hit)<=tol and z.photons[j].s==side for h,j in hits): raise ValueError('simultaneous same-wall impacts unsupported')
        if hit<0 or (hit>0 and z.t+hit==z.t): raise ValueError('unresolved event time')
        old=z; d=drift(z,hit); l,r=d.left,d.right
        qs=list(d.photons); q=qs[i]; b=r if side==1 else l
        # Snap exact colliding point; roundoff at other boundaries only.
        q=Photon(b.x,q.e,q.s); b,q=reflect(b,q); qs[i]=q
        if side==1: r=b
        else: l=b
        for j,qj in enumerate(qs):
            if qj.x<l.x or qj.x>r.x:
                x=min(r.x,max(l.x,qj.x))
                if abs(qj.x-x)>tol: raise ValueError('photon escaped')
                qs[j]=Photon(x,qj.e,qj.s)
        z=validate(State(l,r,tuple(qs),d.t)); history.append(z)
        events.append({'t':z.t,'wall':'right' if side==1 else 'left','photon':i,'incoming_energy':old.photons[i].e,'outgoing_energy':q.e})
    for s in history:
        e,p,x=s.ledger(); error=np.maximum(error,np.abs([e-E,p-P,x-X-(s.t-t0)*P/E]))
    return {'state':z,'history':history,'events':events,'max_energy_error':float(error[0]),'max_momentum_error':float(error[1]),'max_center_energy_error':float(error[2])}

class EnclosureTests(unittest.TestCase):
    def cavity(self, p=0.): return State(Mirror(-1,0,10),Mirror(1,p,10),(Photon(0,.5,1),))
    def test_rest_reflection(self):
        b,q=reflect(Mirror(1,0,10),Photon(1,.5,1)); self.assertAlmostEqual(q.e,5/11); self.assertAlmostEqual(b.p,.5+5/11); self.assertAlmostEqual(b.energy+q.e,10.5)
    def test_moving_reflection(self):
        for p in (-20.,-1.,0.,1.,20.):
            for s in (-1,1):
                b=Mirror(0,p,3); q=Photon(0,2,s); c,d=reflect(b,q); self.assertAlmostEqual(c.energy+d.e,b.energy+q.e,places=12); self.assertAlmostEqual(c.p+d.s*d.e,p+s*q.e,places=12)
    def test_inverse(self):
        b=Mirror(0,2,7); q=Photon(0,.4,1); c,d=reflect(b,q); f,g=reflect(Mirror(0,-c.p,c.m),Photon(0,d.e,-d.s)); self.assertAlmostEqual(f.p,-b.p); self.assertAlmostEqual(g.e,q.e)
    def test_recoil(self):
        o=evolve(self.cavity(),2); self.assertEqual(len(o['events']),1); self.assertGreater(o['state'].right.p,0); self.assertEqual(o['state'].left.p,0)
    def test_many_bounces(self):
        o=evolve(self.cavity(),40); self.assertGreater(len(o['events']),5); self.assertLess(o['max_energy_error'],1e-12); self.assertLess(o['max_momentum_error'],1e-12); self.assertLess(o['max_center_energy_error'],1e-12)
    def test_zero_total_momentum(self):
        z=State(Mirror(-1,-.5,10),Mirror(1,0,10),(Photon(0,.5,1),)); o=evolve(z,20); self.assertLess(o['max_center_energy_error'],1e-12); self.assertAlmostEqual(o['state'].ledger()[2],z.ledger()[2])
    def test_empty(self):
        z=State(Mirror(-1,-1,10),Mirror(1,1,10),()); o=evolve(z,2); self.assertEqual(len(o['events']),0); self.assertAlmostEqual(o['state'].left.x,-1-2/math.sqrt(101))
    def test_multiple(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(-.2,.3,-1),Photon(.4,.1,1))); o=evolve(z,12); self.assertGreater(len(o['events']),5); self.assertLess(o['max_energy_error'],1e-12)
    def test_opposite_simultaneous(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(0,.2,-1),Photon(0,.2,1))); o=evolve(z,2); self.assertEqual(len(o['events']),2); self.assertAlmostEqual(o['state'].left.p,-o['state'].right.p)
    def test_same_wall_simultaneous_rejected(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(0,.2,1),Photon(0,.3,1))); self.assertRaises(ValueError,evolve,z,2)
    def test_contact_rejected(self): self.assertRaises(ValueError,evolve,State(Mirror(-1,2,1),Mirror(1,-2,1),()),2)
    def test_event_budget(self): self.assertRaises(ValueError,evolve,self.cavity(),40,1)
    def test_invalid(self):
        for q in (Photon(2,.1,1),Photon(0,-.1,1),Photon(0,.1,0),Photon(float('nan'),.1,1)):
            self.assertRaises(ValueError,evolve,State(Mirror(-1,0,10),Mirror(1,0,10),(q,)),2)
    def test_translation(self):
        a=self.cavity(); b=State(Mirror(4,0,10),Mirror(6,0,10),(Photon(5,.5,1),)); x=evolve(a,8); y=evolve(b,8); self.assertEqual(len(x['events']),len(y['events'])); self.assertAlmostEqual(y['state'].left.x-x['state'].left.x,5); self.assertAlmostEqual(x['state'].left.p,y['state'].left.p)
    def test_restart(self):
        z=self.cavity(); a=evolve(z,8)['state']; b=evolve(evolve(z,3)['state'],8)['state']; self.assertAlmostEqual(a.left.p,b.left.p); self.assertAlmostEqual(a.photons[0].x,b.photons[0].x)
    def test_endpoint_hit(self):
        a=evolve(self.cavity(),1); self.assertEqual(len(a['events']),1); self.assertEqual(a['state'].photons[0].s,-1)

    def test_simultaneous_endpoint(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(0,.2,-1),Photon(0,.2,1)))
        o=evolve(z,1); self.assertEqual(len(o['events']),2); self.assertEqual([q.s for q in o['state'].photons],[1,-1])
    def test_boost_covariance_of_scattering(self):
        for v in (-.7,.3,.8):
            gamma=1/math.sqrt(1-v*v)
            def boost_b(b): return Mirror(0,gamma*(b.p-v*b.energy),b.m)
            def boost_q(q): return Photon(0,gamma*q.e*(1-v*q.s),q.s)
            b=Mirror(0,2,7); q=Photon(0,.4,1); c,d=reflect(b,q)
            f,g=reflect(boost_b(b),boost_q(q)); self.assertAlmostEqual(f.p,boost_b(c).p,places=12); self.assertAlmostEqual(g.e,boost_q(d).e,places=12)
    def test_initial_boundary_impact(self):
        z=State(Mirror(-1,0,10),Mirror(1,0,10),(Photon(1,.2,1),)); o=evolve(z,0); self.assertEqual(len(o['events']),1); self.assertEqual(o['state'].photons[0].s,-1)
