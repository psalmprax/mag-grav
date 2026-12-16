"""Repeated causal elastic reflections after one external radiation pulse.
Hard phase in 1+1 Minkowski spacetime, c=1, relaxed density=1.
Inverse null maps in material-coordinate space avoid recursive reflections.
Radiation is not confined; its outgoing contribution remains in the ledger.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from r27_radiation_rod import LoadedRod

@dataclass(frozen=True)
class ReflectingRod:
    pulse: LoadedRod = LoadedRod()

    def __post_init__(self):
        if not isinstance(self.pulse, LoadedRod):
            raise ValueError('expected LoadedRod')
        if self.finish >= self.pulse.length:
            raise ValueError('pulse must finish before first far-end reflection')

    @property
    def period(self): return 2*self.pulse.length
    @property
    def end(self): return self.pulse.V(self.pulse.duration)
    @property
    def finish(self): return (self.end+self.pulse.duration)/2
    @property
    def gcycle(self): return self.period-self.end+self.pulse.duration
    @property
    def fcycle(self): return self.period-self.end+self.b2primitive(self.pulse.duration)

    def b2primitive(self,v):
        T=self.pulse.duration; a=self.pulse.amplitude; z=min(max(v,0.),T)
        k=math.pi/T
        return v+2*a*(z/2-math.sin(2*k*z)/(4*k))+a*a*(3*z/8-math.sin(2*k*z)/(4*k)+math.sin(4*k*z)/(32*k))

    def phase_inverse(self,r):
        if r>=self.end: return self.pulse.duration+r-self.end
        if r<=0: return r
        return brentq(lambda v:self.pulse.V(v)-r,0,self.pulse.duration,xtol=1e-14)

    def _map(self,s,plus):
        # U_F(s)=s until s=2L; U_G(s)=s for negative labels.
        offset=self.period if plus else 0.
        if s<=offset: return s,1.
        k,r=divmod(s-offset,self.period)
        v=self.phase_inverse(r); b=self.pulse.b(v)
        if plus: return offset+k*self.fcycle+self.b2primitive(v),b
        return k*self.gcycle+v,1/b

    def check_time(self,t):
        if not math.isfinite(t) or not 0<=t<=100*self.pulse.length:
            raise ValueError('outside supported time domain')

    def point(self,t,X):
        self.check_time(t)
        if not math.isfinite(X) or not 0<=X<=self.pulse.length:
            raise ValueError('outside material')
        s=brentq(lambda z:(self._map(z+2*X,True)[0]+self._map(z,False)[0])/2-t,
                 -self.period,2*t+1,xtol=1e-13)
        u,A=self._map(s+2*X,True); v,B=self._map(s,False)
        a,b=1/A,1/B
        return dict(x=(u-v)/2,u=u,v=v,s=s,a=a,b=b,velocity=(b-a)/(a+b),
                    jacobian=2*A*B/(A+B),n2=a*b,pressure=(a*b-1)/2,
                    energy=(a*a+b*b+2)/4,momentum=(b*b-a*a)/4,stress=(a*a+b*b-2)/4)

    def _cuts(self,lo,hi,plus):
        offset=self.period if plus else 0.
        k0=max(0,math.floor((lo-offset)/self.period)); k1=max(0,math.floor((hi-offset)/self.period))
        return sorted(z for k in range(k0,k1+1) for z in (offset+k*self.period,offset+k*self.period+self.end) if lo<z<hi)

    def _integrate(self,f,lo,hi,plus):
        if hi<=lo: return 0.
        return quad(f,lo,hi,points=self._cuts(lo,hi,plus),epsabs=2e-12,epsrel=2e-12,limit=250)[0]

    def ledger(self,t):
        l,r=self.point(t,0),self.point(t,self.pulse.length)
        # ∫ a² dx = ∫ ds_F/U_F'; ∫ b² dx = ∫ ds_G/U_G'.
        f0,f1=l['s'],r['s']+self.period; g0,g1=r['s'],l['s']
        def density(s,plus): return 1/self._map(s,plus)[1]
        ia=self._integrate(lambda s:density(s,True),f0,f1,True)
        ib=self._integrate(lambda s:density(s,False),g0,g1,False)
        qa=self._integrate(lambda s:(self._map(s,True)[0]-t)*density(s,True),f0,f1,True)
        qb=self._integrate(lambda s:(t-self._map(s,False)[0])*density(s,False),g0,g1,False)
        re=(ia+ib+2*(r['x']-l['x']))/4; rp=(ib-ia)/4
        rq=(qa+qb+r['x']**2-l['x']**2)/4
        p=self.pulse; v=min(max(l['v'],0.),p.duration)
        def integ(f,a,b): return quad(f,a,b,epsabs=1e-12,epsrel=1e-12)[0] if b>a else 0.
        ie=integ(p.incident,v,p.duration); iq=integ(lambda z:(t-z)*p.incident(z),v,p.duration)
        oe=integ(lambda z:p.reflected(z)*p.b(z),0,v)
        oq=integ(lambda z:(p.V(z)-t)*p.reflected(z)*p.b(z),0,v)
        E=re+ie+oe; P=rp+ie-oe; Q=rq+iq+oq
        return dict(time=t,energy=E,momentum=P,center=Q/E,invariant_mass=math.sqrt((E-P)*(E+P)),
                    rod_energy=re,rod_momentum=rp,rod_center=rq/re,incident_energy=ie,reflected_energy=oe,
                    left=l['x'],right=r['x'],length=r['x']-l['x'],left_pressure=l['pressure'],right_pressure=r['pressure'])

class TestReflectingRod(unittest.TestCase):
    def test_pre_reflection(self):
        m=ReflectingRod()
        for t in (0,.1,.4,.7,1.,2.99):
            a=m.ledger(t); b=m.pulse.ledger(t)
            for k in b: self.assertAlmostEqual(a[k],b[k],places=10)
    def test_primitive(self):
        m=ReflectingRod()
        for v in (-.1,.1,.3,.5,.9):
            self.assertAlmostEqual((m.b2primitive(v+1e-6)-m.b2primitive(v-1e-6))/2e-6,m.pulse.b(v)**2,places=8)
    def test_right_traction(self):
        m=ReflectingRod()
        for t in np.linspace(0,30,121): self.assertAlmostEqual(m.point(t,3)['pressure'],0,places=12)
    def test_left_traction(self):
        m=ReflectingRod()
        for t in np.linspace(m.finish,30,121): self.assertAlmostEqual(m.point(t,0)['pressure'],0,places=12)
    def test_loaded_left(self):
        m=ReflectingRod()
        for t in (.1,.2,.3,.4,.5): self.assertAlmostEqual(m.point(t,0)['pressure'],m.pulse.boundary(t)['pressure'],places=12)
    def test_conservation(self):
        m=ReflectingRod(); d=m.ledger(0)
        for t in (1,3,3.2,3.5,4,6,6.3,7,9,15,30,60,150,299):
            a=m.ledger(t)
            for k in ('energy','momentum','invariant_mass'): self.assertAlmostEqual(a[k],d[k],places=10)
            self.assertAlmostEqual(a['center'],d['center']+t*d['momentum']/d['energy'],places=10)
    def test_rod_conservation(self):
        m=ReflectingRod(); d=m.ledger(1)
        for t in (3.4,6.3,9.3,30.2):
            a=m.ledger(t)
            for k in ('rod_energy','rod_momentum'): self.assertAlmostEqual(a[k],d[k],places=11)
            self.assertAlmostEqual(a['rod_center'],d['rod_center']+(t-1)*d['rod_momentum']/d['rod_energy'],places=10)
    def test_periodic_translation(self):
        m=ReflectingRod(); dt=(m.fcycle+m.gcycle)/2; dx=(m.fcycle-m.gcycle)/2
        for t in (1.,3.4,6.3):
            for X in (0,.2,1.5,2.7,3):
                a,b=m.point(t,X),m.point(t+dt,X)
                self.assertAlmostEqual(b['x']-a['x'],dx,places=11)
                for k in ('pressure','velocity','energy'): self.assertAlmostEqual(a[k],b[k],places=11)
    def test_causal_arrival(self):
        m=ReflectingRod(); self.assertEqual(m.point(2.99,3)['x'],3)
        self.assertGreater(m.point(3.2,3)['x'],3)
        self.assertAlmostEqual(m.point(3.2,0)['x'],m.pulse.amplitude*m.pulse.duration/4)
    def test_vacuum(self):
        m=ReflectingRod(LoadedRod(amplitude=0))
        for t in (0,1,3,17,100):
            a=m.ledger(t); self.assertAlmostEqual(a['energy'],3); self.assertAlmostEqual(a['momentum'],0); self.assertAlmostEqual(a['left'],0); self.assertAlmostEqual(a['right'],3)
    def test_jacobian(self):
        m=ReflectingRod(); t=3.4; X=2.8; h=1e-6; p=m.point(t,X)
        self.assertAlmostEqual((m.point(t,X+h)['x']-m.point(t,X-h)['x'])/(2*h),p['jacobian'],places=8)
        self.assertAlmostEqual((m.point(t+h,X)['x']-m.point(t-h,X)['x'])/(2*h),p['velocity'],places=8)
    def test_independent_material_quadrature(self):
        m=ReflectingRod(); t=3.5; d=m.ledger(t)
        for key,target in [('energy','rod_energy'),('momentum','rod_momentum')]:
            z=quad(lambda X:m.point(t,X)[key]*m.point(t,X)['jacobian'],0,3,epsabs=1e-9,limit=200)[0]
            self.assertAlmostEqual(z,d[target],places=8)
    def test_dominant_energy_and_order(self):
        m=ReflectingRod(LoadedRod(amplitude=4,duration=.3))
        for t in (1,3.3,6.4,10):
            p=[m.point(t,X) for X in np.linspace(0,3,31)]
            self.assertTrue(all(b['x']>a['x'] for a,b in zip(p,p[1:])))
            for a in p:
                self.assertGreater(a['n2'],0); self.assertGreater(a['energy'],abs(a['momentum'])); self.assertLess(abs(a['velocity']),1)
    def test_invalid(self):
        with self.assertRaises(ValueError): ReflectingRod(LoadedRod(duration=2,amplitude=4))
        m=ReflectingRod()
        for t,X in ((-1,0),(301,0),(0,-1),(0,4),(float('nan'),0)):
            with self.assertRaises(ValueError): m.point(t,X)
    def test_symbolic_free_boundary(self):
        import sympy as sp
        b=sp.symbols('b',positive=True); a=1/b; w=(b-a)/(b+a)
        e=(a*a+b*b+2)/4; p=(b*b-a*a)/4; s=(a*a+b*b-2)/4
        self.assertEqual(sp.simplify(p-w*e),0); self.assertEqual(sp.simplify(s-w*p),0)
    def test_symbolic_two_way_bulk(self):
        import sympy as sp
        t,x=sp.symbols('t x'); a=sp.Function('a')(t+x); b=sp.Function('b')(t-x)
        e=(a*a+b*b+2)/4; p=(b*b-a*a)/4; s=(a*a+b*b-2)/4
        self.assertEqual(sp.simplify(sp.diff(e,t)+sp.diff(p,x)),0)
        self.assertEqual(sp.simplify(sp.diff(p,t)+sp.diff(s,x)),0)
    def test_nondefault_pulses(self):
        for p in (LoadedRod(length=.5,duration=.05,amplitude=4),LoadedRod(length=9,duration=2,amplitude=.01),LoadedRod(length=4,duration=1,amplitude=2)):
            m=ReflectingRod(p); d=m.ledger(0)
            for t in (p.length,2.1*p.length,10*p.length,99*p.length):
                a=m.ledger(t)
                for key in ('energy','momentum','invariant_mass'): self.assertAlmostEqual(a[key],d[key],places=9)
                self.assertAlmostEqual(a['center'],d['center']+t*d['momentum']/d['energy'],places=9)
    def test_null_map_increments(self):
        m=ReflectingRod(); d=m.ledger(1)
        self.assertAlmostEqual((m.fcycle+m.gcycle)/2,2*d['rod_energy'])
        self.assertAlmostEqual((m.fcycle-m.gcycle)/2,2*d['rod_momentum'])
        for s in (6.,6.1,6.8,7.2,12.4,100.1):
            for plus,cycle in ((True,m.fcycle),(False,m.gcycle)):
                u,A=m._map(s,plus); v,B=m._map(s+m.period,plus)
                self.assertAlmostEqual(v-u,cycle,places=11); self.assertAlmostEqual(A,B,places=11)
