"""Finite hard-phase rod loaded by a smooth perfectly reflected plane pulse.
1+1 flat spacetime, c=1, relaxed line density=1. Valid before the
first compression characteristic reaches the initially free far end.
The radiation is external to the rod but included in the global ledger.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

@dataclass(frozen=True)
class LoadedRod:
    length: float = 3.
    duration: float = .6
    amplitude: float = .8

    def __post_init__(self):
        if not (math.isfinite(self.length) and .1 <= self.length <= 100 and
                math.isfinite(self.duration) and .01 <= self.duration < self.length and
                math.isfinite(self.amplitude) and 0 <= self.amplitude <= 4):
            raise ValueError('unsupported pulse or rod')

    def b(self,v):
        return 1+self.amplitude*math.sin(math.pi*v/self.duration)**2 if 0<v<self.duration else 1.

    def V(self,v):
        z=min(max(v,0.),self.duration)
        return v+self.amplitude*(z/2-self.duration*math.sin(2*math.pi*z/self.duration)/(4*math.pi))

    def incident(self,v):
        b=self.b(v)
        return b*(b-1)/4

    def reflected(self,v):
        return self.incident(v)/self.b(v)**2

    def check_time(self,t):
        if not math.isfinite(t) or not 0<=t<self.length:
            raise ValueError('outside pre-far-end-interaction domain')

    def boundary(self,t):
        self.check_time(t)
        v=brentq(lambda z:(self.V(z)+z)/2-t,0,t,xtol=1e-14) if t else 0.
        b=self.b(v); u=self.V(v); w=(b-1)/(b+1)
        return dict(v=v,u=u,x=(u-v)/2,velocity=w,pressure=(b-1)/2)

    def rod_state(self,v):
        b=self.b(v); p=(b*b-1)/4
        return dict(energy=1+p,momentum=p,stress=p,n2=b,pressure=(b-1)/2)

    def interface(self,t):
        d=self.boundary(t); v,w=d['v'],d['velocity']; r=self.rod_state(v)
        i,j=self.incident(v),self.reflected(v)
        e,p,s=i+j,i-j,i+j
        return dict(**d,incident=i,reflected=j,
                    energy_jump=r['momentum']-w*r['energy']-(p-w*e),
                    momentum_jump=r['stress']-w*r['momentum']-(s-w*p),
                    rest_flux_mismatch=i*(1-w)/(1+w)-j*(1+w)/(1-w))

    def ledger(self,t):
        d=self.boundary(t); v=d['v']; L=self.length; T=self.duration
        def integrate(f,a,b):
            if b<=a: return 0.
            return quad(f,a,b,points=[z for z in (0.,T) if a<z<b],epsabs=1e-12,epsrel=1e-12)[0]
        # Rod x=t-v; incoming light x=t-v; reflected light x=V(v)-t, du=b dv.
        re=integrate(lambda z:self.rod_state(z)['energy'],t-L,v)
        rp=integrate(lambda z:self.rod_state(z)['momentum'],t-L,v)
        rq=integrate(lambda z:(t-z)*self.rod_state(z)['energy'],t-L,v)
        ie=integrate(self.incident,v,max(v,T))
        iq=integrate(lambda z:(t-z)*self.incident(z),v,max(v,T))
        oe=integrate(lambda z:self.reflected(z)*self.b(z),0,v)
        oq=integrate(lambda z:(self.V(z)-t)*self.reflected(z)*self.b(z),0,v)
        E=re+ie+oe; P=rp+ie-oe; Q=rq+iq+oq
        return dict(time=t,rod_energy=re,rod_momentum=rp,incident_energy=ie,reflected_energy=oe,
                    energy=E,momentum=P,center=Q/E,invariant_mass=math.sqrt((E-P)*(E+P)),
                    left=d['x'],right=L,length=L-d['x'])

    def local_residual(self,t,x,h=1e-5):
        self.check_time(t)
        if not math.isfinite(h) or h<=0: raise ValueError('invalid step')
        hx=h/2
        for tt,xx in ((t+h,x),(t-h,x),(t,x+hx),(t,x-hx)):
            if not self.boundary(tt)['x']<xx<self.length: raise ValueError('stencil outside rod')
        a,b=self.rod_state(t+h-x),self.rod_state(t-h-x)
        c,d=self.rod_state(t-x-hx),self.rod_state(t-x+hx)
        return ((a['energy']-b['energy'])/(2*h)+(c['momentum']-d['momentum'])/(2*hx),
                (a['momentum']-b['momentum'])/(2*h)+(c['stress']-d['stress'])/(2*hx))

class TestLoadedRod(unittest.TestCase):
    def test_vacuum(self):
        m=LoadedRod(amplitude=0)
        for t in (0,.5,2.):
            d=m.ledger(t); self.assertAlmostEqual(d['energy'],3); self.assertAlmostEqual(d['center'],1.5); self.assertEqual(d['left'],0)
    def test_primitive(self):
        m=LoadedRod()
        for v in (-.3,.1,.3,.5,.9):
            self.assertAlmostEqual((m.V(v+1e-6)-m.V(v-1e-6))/2e-6,m.b(v),places=8)
    def test_initial_energy(self):
        m=LoadedRod(); a=m.amplitude; T=m.duration
        self.assertAlmostEqual(m.ledger(0)['incident_energy'],T*(a/2+3*a*a/8)/4)
    def test_interface(self):
        m=LoadedRod()
        for t in np.linspace(0,2.9,41):
            d=m.interface(t)
            for k in ('energy_jump','momentum_jump','rest_flux_mismatch'): self.assertAlmostEqual(d[k],0,places=13)
    def test_boundary_velocity(self):
        m=LoadedRod(); t=.35; h=1e-6
        self.assertAlmostEqual((m.boundary(t+h)['x']-m.boundary(t-h)['x'])/(2*h),m.boundary(t)['velocity'],places=9)
    def test_pressure(self):
        m=LoadedRod(); d=m.interface(.3); w=d['velocity']
        self.assertAlmostEqual(d['pressure'],2*d['incident']*(1-w)/(1+w))
    def test_conservation(self):
        m=LoadedRod(); a=m.ledger(0)
        for t in np.linspace(0,2.99,31):
            d=m.ledger(t)
            for k in ('energy','momentum','invariant_mass'): self.assertAlmostEqual(d[k],a[k],places=11)
    def test_center(self):
        m=LoadedRod(); a=m.ledger(0)
        for t in np.linspace(0,2.9,25):
            self.assertAlmostEqual(m.ledger(t)['center'],a['center']+a['momentum']/a['energy']*t,places=11)
    def test_final_pulse(self):
        m=LoadedRod(); a=m.ledger(0); d=m.ledger(2)
        self.assertEqual(d['incident_energy'],0); self.assertAlmostEqual(d['reflected_energy'],m.amplitude*m.duration/8)
        self.assertAlmostEqual(d['left'],m.amplitude*m.duration/4)
        self.assertAlmostEqual(d['rod_energy']-a['rod_energy'],a['incident_energy']-d['reflected_energy'])
    def test_causal_front(self):
        m=LoadedRod(); t=.4
        self.assertEqual(m.rod_state(t-(t+.1))['energy'],1)
        self.assertEqual(m.rod_state(t-(t+.1))['stress'],0)
        self.assertEqual(m.ledger(t)['right'],m.length)
    def test_local_convergence(self):
        m=LoadedRod(); errs=[max(map(abs,m.local_residual(.7,.47,h))) for h in (.002,.001,.0005)]
        self.assertLess(errs[1],errs[0]/3.8); self.assertLess(errs[2],errs[1]/3.8)
    def test_dominant_energy(self):
        m=LoadedRod(amplitude=4)
        for v in np.linspace(0,m.duration,30):
            r=m.rod_state(v); self.assertGreater(r['energy'],abs(r['momentum'])); self.assertGreaterEqual(r['n2'],1)
    def test_invalid(self):
        for kw in ({'length':0},{'duration':4},{'amplitude':-1},{'amplitude':float('nan')}):
            with self.assertRaises(ValueError): LoadedRod(**kw)
        for t in (-1,3,float('nan')):
            with self.assertRaises(ValueError): LoadedRod().ledger(t)
        with self.assertRaises(ValueError): LoadedRod().local_residual(.2,2,0)
    def test_symbolic_jump(self):
        import sympy as sp
        b=sp.symbols('b',positive=True); w=(b-1)/(b+1); i=b*(b-1)/4; j=i/b**2; p=(b*b-1)/4
        self.assertEqual(sp.simplify(p-w*(1+p)-(i-j-w*(i+j))),0)
        self.assertEqual(sp.simplify(p-w*p-(i+j-w*(i-j))),0)
    def test_symbolic_bulk(self):
        import sympy as sp
        t,x=sp.symbols('t x'); b=sp.Function('b')(t-x); p=(b*b-1)/4
        self.assertEqual(sp.simplify(sp.diff(1+p,t)+sp.diff(p,x)),0)
        self.assertEqual(sp.simplify(sp.diff(p,t)+sp.diff(p,x)),0)
