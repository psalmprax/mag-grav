"""Finite hard-phase rods with returning elastic characteristics and trapped null radiation.
1+1 flat spacetime, c=rho0=1. Piecewise constant, event-driven. Not a bound 3D shell.
"""
import math
import unittest
from r29_cavity import Cavity, Front


def loaded(b,I):
    """Incoming elastic characteristic b and incident lab-frame null intensity I."""
    if not (math.isfinite(b) and .05 <= b <= 20 and math.isfinite(I) and 0 <= I <= 1):
        raise ValueError('unsupported boundary state')
    a=(1/b+math.sqrt(1/b**2+16*I))/2
    return a, (a-b)/(a+b), I*(b/a)**2


class ReturningCavity(Cavity):
    def __init__(self, **kw):
        self.outer=[0.,0.]; self.ow=[0.,0.]
        self.inner_state=[[1.,1.],[1.,1.]]
        self.outer_state=[[1.,1.],[1.,1.]]
        self.ef=[[],[]]; self.out=[0.,0.]; self.outer_events=[]; self.failed=False
        # superclass calls virtual ledger before outer positions are set
        self._initializing=True
        super().__init__(**kw)
        self.outer=[self.length,self.length]
        self._initializing=False
        self.initial=self.ledger()

    def _local(self,j): return (2*j-1)*(self.x[j]-(self.gap if j else 0.))

    def _move(self,dt):
        super()._move(dt)
        self.outer=[x+w*dt for x,w in zip(self.outer,self.ow)]
        if not (self.x[0]<self.x[1] and all(self.outer[j]>self._local(j) for j in (0,1))):
            raise RuntimeError("collapsed rod or radiation gap")

    def advance(self,t):
        if self.failed: raise RuntimeError('failed state; restart required')
        if not math.isfinite(t) or not self.t<=t<=1000: raise ValueError('unsupported time')
        try:
            return self._advance(t)
        except Exception:
            self.failed=True
            raise

    def _advance(self,t):
        while True:
            arrivals=[]
            for f in self.fronts:
                j=int(f.d==1)
                arrivals.append(((self.x[j]-f.at(self.t))/(f.d-self.w[j]),j,'light',f))
            for j in (0,1):
                for f in self.ef[j]:
                    end=self.outer[j] if f.d==1 else self._local(j)
                    vel=self.ow[j] if f.d==1 else (2*j-1)*self.w[j]
                    arrivals.append(((end-f.at(self.t))/(f.d-vel),j,'outer' if f.d==1 else 'inner',f))
            if any(z[0]<-1e-10 for z in arrivals): raise RuntimeError('escaped characteristic')
            dt=max(0.,min((z[0] for z in arrivals),default=math.inf))
            if dt>t-self.t:
                self._move(t-self.t); break
            self._move(dt)
            hits=[z for z in arrivals if abs(z[0]-dt)<=1e-12]
            for j in (0,1):
                hs=[z for z in hits if z[1]==j]
                if not hs: continue
                for _,_,kind,f in hs:
                    (self.fronts if kind=='light' else self.ef[j]).remove(f)
                if any(z[2]=='outer' for z in hs):
                    a,b=self.outer_state[j]; na=a+math.fsum(z[3].delta for z in hs if z[2]=='outer')
                    if not (.05<=na<=20): raise ValueError('unsupported outer state')
                    nb=1/na
                    self.outer_state[j]=[na,nb]; self.ow[j]=(na-nb)/(na+nb)
                    if nb!=b: self.ef[j].append(Front(self.t,self.outer[j],-1,nb-b))
                    self.outer_events.append((self.t,j,na,nb))
                if any(z[2]!='outer' for z in hs):
                    a,b=self.inner_state[j]; nb=b+math.fsum(z[3].delta for z in hs if z[2]=='inner')
                    I=self.i[j]+math.fsum(z[3].delta for z in hs if z[2]=='light')
                    if -1e-14<I<0: I=0.
                    na,v,out=loaded(nb,I)
                    self.inner_state[j]=[na,nb]; self.i[j]=I; self.w[j]=(2*j-1)*v
                    if na!=a: self.ef[j].append(Front(self.t,self._local(j),1,na-a))
                    if out!=self.out[j]: self.fronts.append(Front(self.t,self.x[j],1-2*j,out-self.out[j]))
                    self.out[j]=out
                    self.events.append(dict(time=self.t,side=j,incident=I,reflected=out,velocity=self.w[j],pressure=(na*nb-1)/2,returning=any(z[2]=='inner' for z in hs)))
            if len(self.events)+len(self.outer_events)>5000: raise RuntimeError('event budget exceeded')
            if self.t>=t: break
        return self.ledger()

    def _rod(self,j):
        if self._initializing: return super()._rod(j)
        a,b=self.inner_state[j]; pos=self._local(j); d=2*j-1; origin=self.gap if j else 0.
        pieces=[]; material=[]
        def add(end):
            if end<pos-1e-9: raise RuntimeError('elastic characteristic ordering')
            l,r=sorted((origin+d*pos,origin+d*end))
            e=(a*a+b*b+2)/4; p=d*(a*a-b*b)/4
            pieces.append(self._segment(l,r,e,p)); material.append((end-pos)*(a+b)/2)
        for f in sorted(self.ef[j],key=lambda f:f.at(self.t)):
            end=f.at(self.t); add(end); pos=end
            if f.d==1: a-=f.delta
            else: b+=f.delta
        add(self.outer[j])
        if max(abs(a-self.outer_state[j][0]),abs(b-self.outer_state[j][1]))>1e-9: raise RuntimeError('elastic state mismatch')
        return tuple(math.fsum(p[i] for p in pieces) for i in range(3))+(math.fsum(material),)

    def _light(self,d):
        if self._initializing: return super()._light(d)
        j=int(d==1); pos=self.x[j]; val=self.i[j]; pieces=[]
        for f in sorted((f for f in self.fronts if f.d==d),key=lambda f:d*f.at(self.t),reverse=True):
            end=f.at(self.t)
            if d*(pos-end)<-1e-9: raise RuntimeError('radiation ordering')
            pieces.append(self._segment(min(pos,end),max(pos,end),val,d*val)); pos=end; val+=f.delta
            if val < -1e-12: raise RuntimeError('negative radiation density')
        end=self.x[1-j]
        if d*(pos-end)<-1e-9 or abs(val-self.out[1-j])>1e-9: raise RuntimeError('radiation boundary mismatch')
        pieces.append(self._segment(min(pos,end),max(pos,end),val,d*val))
        return tuple(math.fsum(p[i] for p in pieces) for i in range(3))

class TestReturning(unittest.TestCase):
    def test_pre_return(self):
        for kw in ({},{'counter_intensity':.08},{'direction':-1}):
            a,b=Cavity(**kw),ReturningCavity(**kw)
            for t in (0,.4,.9,3,10,19):
                x,y=a.advance(t),b.advance(t)
                for k in x: self.assertAlmostEqual(x[k],y[k],places=10,msg=k)
    def test_vacuum(self):
        m=ReturningCavity(intensity=0,length=2); d=m.advance(100)
        self.assertEqual(d['energy'],4); self.assertEqual(d['events'],0); self.assertEqual(m.outer_events,[])
    def test_first_outer_and_return(self):
        m=ReturningCavity(length=2); m.advance(2.39); self.assertEqual(len(m.outer_events),0)
        m.advance(2.41); self.assertEqual(len(m.outer_events),1)
        self.assertFalse(any(e['returning'] for e in m.events)); m.advance(6)
        self.assertTrue(any(e['returning'] for e in m.events))
        self.assertEqual({e[1] for e in m.outer_events},{0,1})
    def check_ledger(self,m,times):
        a=m.initial
        for t in times:
            x=m.advance(t)
            for k in ('energy','momentum','invariant_mass','left_material','right_material'):
                self.assertAlmostEqual(x[k],a[k],places=10,msg=k)
            self.assertAlmostEqual(x['center'],a['center']+t*a['momentum']/a['energy'],places=10)
            self.assertGreater(x['radiation_energy'],0)
            self.assertGreater(x['right'],x['left'])
    def test_long_ledger(self): self.check_ledger(ReturningCavity(),range(1,101))
    def test_short_rods(self): self.check_ledger(ReturningCavity(length=2,intensity=.05),range(1,23))
    def test_asymmetric(self): self.check_ledger(ReturningCavity(length=2,intensity=.1,counter_intensity=.05),range(1,23))
    def test_balanced(self):
        m=ReturningCavity(lo=.3,hi=.7,counter_intensity=.15)
        self.check_ledger(m,range(1,81))
        self.assertAlmostEqual(m.ledger()['center'],.5,places=11)
        self.assertAlmostEqual(m.x[0]+m.x[1],1,places=11)
    def test_mirror(self):
        a=ReturningCavity(length=2); b=ReturningCavity(length=2,lo=.4,hi=.8,direction=-1)
        for t in (1,5,10,15):
            x,y=a.advance(t),b.advance(t)
            self.assertAlmostEqual(x['left'],1-y['right'],places=11)
            self.assertAlmostEqual(x['momentum'],-y['momentum'],places=11)
    def test_restart_sampling(self):
        a,b=ReturningCavity(length=2),ReturningCavity(length=2)
        x=a.advance(15)
        for t in range(1,16): y=b.advance(t)
        for k in x: self.assertAlmostEqual(x[k],y[k],places=10,msg=k)
    def test_interface_symbolic(self):
        import sympy as s
        a,b=s.symbols('a b',positive=True)
        I=a*(a*b-1)/(4*b); J=I*(b/a)**2; v=(a-b)/(a+b)
        E=(a*a+b*b+2)/4; P=(a*a-b*b)/4; S=(a*a+b*b-2)/4
        self.assertEqual(s.simplify(P-v*E-(I-J-v*(I+J))),0)
        self.assertEqual(s.simplify(S-v*P-(I+J-v*(I-J))),0)
        self.assertEqual(s.simplify((P-v*E).subs(b,1/a)),0)
        self.assertEqual(s.simplify((S-v*P).subs(b,1/a)),0)
    def test_loaded_general(self):
        for b in (.5,1,1.5,2):
            for I in (0,.001,.1,1):
                a,v,J=loaded(b,I)
                self.assertAlmostEqual(a*b-1,4*I*b/a,places=12)
                self.assertLess(abs(v),1); self.assertGreaterEqual(J,0)
    def test_weak_pulse(self):
        m=ReturningCavity(length=2,intensity=1e-12); x=m.advance(8)
        self.assertGreater(x['radiation_energy'],0)
        self.assertAlmostEqual(x['radiation_energy']/m.initial['radiation_energy'],1,places=8)
    def test_invalid(self):
        for b,I in ((0,0),(1,-1),(1,2),(float('nan'),0)):
            with self.assertRaises(ValueError): loaded(b,I)
        m=ReturningCavity(); m.advance(1)
        for t in (0,1001,float('nan')):
            with self.assertRaises(ValueError): m.advance(t)
    def test_failed_state(self):
        m=ReturningCavity(); m.outer[0]=-1
        with self.assertRaises(RuntimeError): m.advance(.1)
        with self.assertRaises(RuntimeError): m.advance(.2)
