"""Exact finite free relativistic rod; c=1, unit reference line density.
Smooth manufactured solutions, not a loaded enclosure or measured material.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

@dataclass(frozen=True)
class Rod:
    length: float = 1.
    amplitude: float = .3
    rapidity: float = 0.

    def __post_init__(self):
        if not (math.isfinite(self.length) and .01 <= self.length <= 100 and
                math.isfinite(self.amplitude) and abs(self.amplitude) <= .8 and
                math.isfinite(self.rapidity) and abs(self.rapidity) <= 2):
            raise ValueError('outside supported parameter domain')

    @property
    def k(self): return math.pi/self.length

    def F(self,u):
        return math.exp(self.rapidity)*(u+self.amplitude*math.sin(self.k*u)/self.k)

    def G(self,v):
        # Unwrapped exact primitive of 1/(1+a cos(k v)).
        L,a,k=self.length,self.amplitude,self.k
        cycles=math.floor((v+L)/(2*L))
        z=k*(v-2*L*cycles)/2
        ang=math.atan2(math.sqrt(1-a)*math.sin(z),math.sqrt(1+a)*math.cos(z))
        return math.exp(-self.rapidity)*2*(ang+math.pi*cycles)/(k*math.sqrt(1-a*a))

    def slopes(self,tau,s):
        a,k=self.amplitude,self.k
        f=math.exp(self.rapidity)*(1+a*math.cos(k*(tau+s)))
        g=math.exp(-self.rapidity)/(1+a*math.cos(k*(tau-s)))
        return f,g

    def event(self,tau,s):
        if not (math.isfinite(tau) and abs(tau)<=1e7 and math.isfinite(s) and 0<=s<=self.length):
            raise ValueError('unsupported event')
        u,v=self.F(tau+s),self.G(tau-s)
        return (u+v)/2,(u-v)/2

    def state(self,tau,s):
        t,x=self.event(tau,s)
        f,g=self.slopes(tau,s)
        xt,xx=(1/f-1/g)/2,(1/f+1/g)/2
        n2=1/(f*g)
        rho,pressure=(n2+1)/2,(n2-1)/2
        e=(xt*xt+xx*xx+1)/2
        p=-xt*xx
        stress=(xt*xt+xx*xx-1)/2
        return dict(t=t,x=x,xt=xt,xx=xx,n2=n2,rho=rho,pressure=pressure,
                    velocity=(f-g)/(f+g),energy=e,momentum=p,stress=stress,
                    jacobian=2*f*g/(f+g))

    def at_time(self,t,s):
        if not (math.isfinite(t) and abs(t)<=1000*self.length and math.isfinite(s) and 0<=s<=self.length):
            raise ValueError('unsupported slice')
        a=abs(self.amplitude); b=self.rapidity
        lower=(math.exp(b)*(1-a)+math.exp(-b)/(1+a))/2
        span=abs(t-self.event(0,s)[0])/lower+1e-10*self.length
        tau=brentq(lambda z:self.event(z,s)[0]-t,-span,span,xtol=5e-14*self.length,rtol=1e-14)
        return self.state(tau,s)

    def ledger(self,t):
        # Integrate on a common inertial time slice, not a material-time slice.
        def integrand(s,key):
            d=self.at_time(t,s)
            v=d['energy']*d['x'] if key=='moment' else d[key]
            return v*d['jacobian']
        E,P,Q=[quad(integrand,0,self.length,args=(key,),epsabs=2e-11,epsrel=2e-11,limit=150)[0]
               for key in ('energy','momentum','moment')]
        left,right=[self.at_time(t,s)['x'] for s in (0,self.length)]
        return dict(time=t,energy=E,momentum=P,moment=Q,center=Q/E,
                    invariant_mass=math.sqrt((E-P)*(E+P)),left=left,right=right,length=right-left)

    def at_event(self,t,x):
        # Independently invert null coordinates; useful for local PDE checks.
        if not all(math.isfinite(z) and abs(z)<=1000*self.length for z in (t,x)):
            raise ValueError('unsupported event')
        bound=1e5*self.length
        u=brentq(lambda u:self.F(u)-t-x,-bound,bound,xtol=5e-14*self.length)
        v=brentq(lambda v:self.G(v)-t+x,-bound,bound,xtol=5e-14*self.length)
        s=(u-v)/2
        return self.state((u+v)/2,s)

    def local_residual(self,t,x,h=1e-5,hx=None):
        hx=h if hx is None else hx
        if not all(math.isfinite(z) and z>0 for z in (h,hx)): raise ValueError('invalid step')
        a,b=self.at_event(t+h,x),self.at_event(t-h,x)
        c,d=self.at_event(t,x+hx),self.at_event(t,x-hx)
        return ((a['energy']-b['energy'])/(2*h)+(c['momentum']-d['momentum'])/(2*hx),
                (a['momentum']-b['momentum'])/(2*h)+(c['stress']-d['stress'])/(2*hx))

class TestRod(unittest.TestCase):
    def test_static(self):
        d=Rod(2,0).ledger(3)
        self.assertAlmostEqual(d['energy'],2); self.assertAlmostEqual(d['center'],1)
        self.assertAlmostEqual(d['momentum'],0); self.assertAlmostEqual(d['length'],2)
    def test_uniform_boost(self):
        b=.7; d=Rod(2,0,b).ledger(3)
        self.assertAlmostEqual(d['energy'],2*math.cosh(b)); self.assertAlmostEqual(d['momentum'],2*math.sinh(b))
        self.assertAlmostEqual(d['length'],2/math.cosh(b)); self.assertAlmostEqual(d['center'],3*math.tanh(b)+1/math.cosh(b))
    def test_primitive(self):
        r=Rod(amplitude=.6,rapidity=.5)
        for v in [-4.2,-1.,-.3,0.,1.,4.7]:
            self.assertAlmostEqual((r.G(v+1e-5)-r.G(v-1e-5))/2e-5,r.slopes(v,0)[1],places=8)
    def test_primitive_integral(self):
        r=Rod(amplitude=-.7,rapidity=-.2)
        for v in [-4.3,.7,3.8]:
            self.assertAlmostEqual(r.G(v),quad(lambda z:r.slopes(z,0)[1],0,v,epsabs=1e-12)[0],places=10)
    def test_free_ends(self):
        r=Rod(amplitude=.7,rapidity=.6)
        for t in np.linspace(-3,3,11):
            for s in (0,r.length):
                d=r.at_time(t,s); self.assertAlmostEqual(d['pressure'],0,places=12)
                self.assertAlmostEqual(d['momentum']-d['velocity']*d['energy'],0,places=11)
                self.assertAlmostEqual(d['stress']-d['velocity']*d['momentum'],0,places=11)
    def test_energy_momentum(self):
        r=Rod(amplitude=.65); base=r.ledger(0)
        for t in [-2,-.4,.8,2.1,5]:
            d=r.ledger(t)
            for k in ('energy','momentum','invariant_mass'): self.assertAlmostEqual(d[k],base[k],places=10)
    def test_center(self):
        r=Rod(amplitude=.65,rapidity=.4); b=r.ledger(0)
        for t in [-1,1,2.4]:
            self.assertAlmostEqual(r.ledger(t)['center'],b['center']+b['momentum']/b['energy']*t,places=10)
    def test_boost(self):
        b=.51; d=Rod(amplitude=.6).ledger(.4); e=Rod(amplitude=.6,rapidity=b).ledger(1.3)
        self.assertAlmostEqual(e['energy'],math.cosh(b)*d['energy']+math.sinh(b)*d['momentum'],places=10)
        self.assertAlmostEqual(e['momentum'],math.sinh(b)*d['energy']+math.cosh(b)*d['momentum'],places=10)
        self.assertAlmostEqual(e['invariant_mass'],d['invariant_mass'],places=10)
    def test_dominant_energy(self):
        r=Rod(amplitude=.8,rapidity=1.1)
        for s in np.linspace(0,1,9):
            d=r.state(.37,s); self.assertGreater(d['rho'],abs(d['pressure'])); self.assertGreater(d['n2'],0); self.assertLess(abs(d['velocity']),1)
    def test_perfect_fluid_tensor(self):
        d=Rod(amplitude=.5).state(.3,.4); v=d['velocity']; w=(d['rho']+d['pressure'])/(1-v*v)
        np.testing.assert_allclose([d['energy'],d['momentum'],d['stress']],[w-d['pressure'],w*v,w*v*v+d['pressure']],atol=1e-13)
    def test_event_inverse(self):
        r=Rod(amplitude=.6); d=r.state(.24,.45); e=r.at_event(d['t'],d['x'])
        self.assertAlmostEqual(d['energy'],e['energy'],places=12)
    def test_local_convergence(self):
        r=Rod(amplitude=.5); d=r.state(.27,.43)
        errs=[max(map(abs,r.local_residual(d['t'],d['x'],h,h/2))) for h in (.002,.001,.0005)]
        self.assertLess(errs[1],errs[0]/3.5); self.assertLess(errs[2],errs[1]/3.5)
    def test_jacobian(self):
        r=Rod(amplitude=.5); t,s=.7,.4; h=1e-5
        j=(r.at_time(t,s+h)['x']-r.at_time(t,s-h)['x'])/(2*h)
        self.assertAlmostEqual(j,r.at_time(t,s)['jacobian'],places=8)
    def test_dynamic_length(self):
        r=Rod(amplitude=.6)
        lengths=[r.ledger(t)['length'] for t in np.linspace(0,2,7)]
        self.assertGreater(max(lengths)-min(lengths),.1)
    def test_invalid(self):
        for kw in ({'length':0},{'amplitude':1},{'rapidity':3},{'amplitude':float('nan')}):
            with self.assertRaises(ValueError): Rod(**kw)
        with self.assertRaises(ValueError): Rod().at_time(0,-.1)
        with self.assertRaises(ValueError): Rod().at_time(float('inf'),0)
        with self.assertRaises(ValueError): Rod().local_residual(0,.5,0)
    def test_null_characteristics(self):
        r=Rod(amplitude=.6); t,x=r.event(.4,.2); u,v=r.event(.5,.3)
        self.assertAlmostEqual(u-t,v-x,places=12)
        u,v=r.event(.5,.1); self.assertAlmostEqual(u-t,x-v,places=12)
    def test_analytic_local_identity(self):
        import sympy as sp
        t,x=sp.symbols('t x'); A=sp.Function('A')(t+x); B=sp.Function('B')(t-x)
        Xt=(A-B)/2; Xx=(A+B)/2
        E=(Xt**2+Xx**2+1)/2; P=-Xt*Xx; S=E-1
        self.assertEqual(sp.simplify(sp.diff(E,t)+sp.diff(P,x)),0)
        self.assertEqual(sp.simplify(sp.diff(P,t)+sp.diff(S,x)),0)
