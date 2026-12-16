"""Two causal hard-phase rods confining piecewise-constant null radiation.
Exact characteristic/event model in 1+1 Minkowski spacetime (c=rho0=1).
Valid before any elastic front can reach either outer free surface (t<min L).
No instantaneous spring, no prescribed wall motion, no external radiation.
"""
from dataclasses import dataclass
import math
import unittest


def response(i):
    if not math.isfinite(i) or not 0 <= i <= 1:
        raise ValueError('unsupported incident intensity')
    k=(1+math.sqrt(1+16*i))/2
    return k,(k-1)/(k+1),i/k**2

@dataclass(frozen=True)
class Front:
    t: float
    x: float
    d: int
    delta: float
    def at(self,t): return self.x+self.d*(t-self.t)

class Cavity:
    def __init__(self,length=20.,gap=1.,lo=.2,hi=.6,intensity=.15, direction=1, counter_intensity=0.):
        if not all(math.isfinite(z) for z in (length,gap,lo,hi,intensity,counter_intensity)) or not (.1<=length<=100 and .1<=gap<=10 and 0<lo<hi<gap and 0<=intensity<=1 and 0<=counter_intensity<=1 and direction in (-1,1)):
            raise ValueError('invalid initial state')
        self.length,self.gap=length,gap
        self.t=0.; self.x=[0.,gap]; self.w=[0.,0.]; self.i=[0.,0.]; self.k=[1.,1.]
        self.hist=[[],[]]; self.events=[]
        self.fronts=[]
        for d,I in ((direction,intensity),(-direction,counter_intensity)):
            if I: self.fronts.extend([Front(0,hi if d==1 else lo,d,I),Front(0,lo if d==1 else hi,d,-I)])
        self.initial=self.ledger()

    def advance(self,t):
        if not math.isfinite(t) or not self.t<=t<self.length: raise ValueError('outside forward pre-far-reflection domain')
        while True:
            arrivals=[]
            for f in self.fronts:
                j=1 if f.d==1 else 0
                dt=(self.x[j]-f.at(self.t))/(f.d-self.w[j])
                if dt < -1e-10: raise RuntimeError('escaped front')
                arrivals.append((max(dt,0.),j,f))
            dt=min((a[0] for a in arrivals),default=math.inf)
            if dt>t-self.t:
                self._move(t-self.t); break
            self._move(dt)
            hits=[a for a in arrivals if abs(a[0]-dt)<=1e-12]
            for j in (0,1):
                fs=[a[2] for a in hits if a[1]==j]
                if not fs: continue
                for f in fs: self.fronts.remove(f)
                old=self.i[j]; new=old+math.fsum(f.delta for f in fs)
                if -1e-14<new<0: new=0.
                k,w,out=response(new); prev=response(old)[2]
                self.i[j]=new; self.k[j]=k; self.w[j]=(2*j-1)*w
                self.hist[j].append((self.t,self.x[j],k))
                if out!=prev: self.fronts.append(Front(self.t,self.x[j],1-2*j,out-prev))
                self.events.append(dict(time=self.t,side=j,incident=new,reflected=out,velocity=self.w[j],pressure=(k-1)/2))
            if len(self.events)>10000: raise RuntimeError('event budget exceeded')
            if self.t>=t: break
        return self.ledger()

    def _move(self,dt):
        self.x=[x+w*dt for x,w in zip(self.x,self.w)]; self.t+=dt

    @staticmethod
    def _segment(l,r,e,p):
        if r<l-1e-10: raise RuntimeError('invalid segment')
        return (max(0,r-l)*e,max(0,r-l)*p,(r*r-l*l)*e/2)

    def _rod(self,j):
        # Newest characteristic is closest to loaded interface. Inward
        # disturbance is null; outer boundary has not yet been reached.
        pos=self.x[j]; k=self.k[j]; d=2*j-1; pieces=[]; material=[]
        history=self.hist[j]
        for idx in range(len(history)-1,-1,-1):
            te,xe,_=history[idx]; end=xe+d*(self.t-te)
            if d*(end-pos)<-1e-10: raise RuntimeError('invalid elastic front ordering')
            material.append(abs(end-pos)*(k+1)/2)
            p=(k*k-1)/4
            pieces.append(self._segment(min(pos,end),max(pos,end),1+p,d*p))
            pos=end; k=history[idx-1][2] if idx else 1.
        far=-self.length if j==0 else self.gap+self.length
        if d*(far-pos)<-1e-10: raise RuntimeError('outer surface interaction unsupported')
        material.append(abs(far-pos))
        pieces.append(self._segment(min(pos,far),max(pos,far),1.,0.))
        return tuple(math.fsum(p[i] for p in pieces) for i in range(3))+(math.fsum(material),)

    def _light(self,d):
        j=1 if d==1 else 0; pos=self.x[j]; val=self.i[j]; pieces=[]
        fs=sorted((f for f in self.fronts if f.d==d),key=lambda f:d*f.at(self.t),reverse=True)
        for f in fs:
            end=f.at(self.t)
            if d*(pos-end)<-1e-10: raise RuntimeError('invalid front ordering')
            pieces.append(self._segment(min(pos,end),max(pos,end),val,d*val)); pos=end; val+=f.delta
            if val < -1e-12: raise RuntimeError('negative radiation density')
        end=self.x[1-j]
        if d*(pos-end)<-1e-10: raise RuntimeError('radiation outside gap')
        if abs(val-response(self.i[1-j])[2])>1e-12: raise RuntimeError('outgoing intensity mismatch')
        pieces.append(self._segment(min(pos,end),max(pos,end),val,d*val))
        return tuple(math.fsum(p[i] for p in pieces) for i in range(3))

    def ledger(self):
        a,b=self._rod(0),self._rod(1); c,d=self._light(1),self._light(-1)
        E,P,Q=(math.fsum(p[i] for p in (a,b,c,d)) for i in range(3))
        return dict(time=self.t,energy=E,momentum=P,center=Q/E,invariant_mass=math.sqrt((E-P)*(E+P)),
                    left_energy=a[0],right_energy=b[0],left_momentum=a[1],right_momentum=b[1],left_material=a[3],right_material=b[3],
                    radiation_energy=c[0]+d[0],radiation_momentum=c[1]+d[1],left=self.x[0],right=self.x[1],events=len(self.events))

class TestCavity(unittest.TestCase):
    def test_initial(self):
        m=Cavity(); self.assertAlmostEqual(m.initial['energy'],40.06); self.assertAlmostEqual(m.initial['momentum'],.06)
    def test_vacuum(self):
        m=Cavity(intensity=0); d=m.advance(19); self.assertEqual(d['events'],0); self.assertEqual(d['left'],0); self.assertEqual(d['right'],1); self.assertEqual(d['energy'],40)
    def test_causal_arrival(self):
        m=Cavity(); self.assertEqual(m.advance(.39)['events'],0); self.assertEqual(m.advance(.41)['events'],1); self.assertGreater(m.x[1],1)
    def test_multiple_reflections(self):
        m=Cavity(); d=m.advance(19); self.assertGreater(d['events'],20); self.assertEqual({e['side'] for e in m.events},{0,1}); self.assertGreater(d['radiation_energy'],0)
    def test_conservation(self):
        m=Cavity(); a=m.initial
        for t in (0,.4,.5,.9,1.3,2,3,5,10,19):
            d=m.advance(t)
            for k in ('energy','momentum','invariant_mass'): self.assertAlmostEqual(d[k],a[k],places=11)
            self.assertAlmostEqual(d['center'],a['center']+t*a['momentum']/a['energy'],places=11)
    def test_partition(self):
        m=Cavity(); d=m.advance(10); self.assertGreater(d['left_energy'],20); self.assertGreater(d['right_energy'],20); self.assertLess(d['radiation_energy'],m.initial['radiation_energy'])
    def test_mirror_symmetry(self):
        a=Cavity(lo=.2,hi=.6); b=Cavity(lo=.4,hi=.8,direction=-1)
        for t in (1,3,10,19):
            x,y=a.advance(t),b.advance(t)
            self.assertAlmostEqual(x['left'],1-y['right'],places=11); self.assertAlmostEqual(x['momentum'],-y['momentum'],places=11); self.assertAlmostEqual(x['center'],1-y['center'],places=11)
    def test_restart_sampling(self):
        a,b=Cavity(),Cavity(); x=a.advance(15)
        for t in range(1,16): y=b.advance(t)
        for k in x: self.assertAlmostEqual(x[k],y[k],places=10)
    def test_interface_jump(self):
        for i in (0,.001,.1,.4,1):
            k,w,j=response(i); p=(k*k-1)/4
            self.assertAlmostEqual(p-w*(1+p),i-j-w*(i+j),places=13)
            self.assertAlmostEqual(p-w*p,i+j-w*(i-j),places=13)
    def test_symbolic_jump(self):
        import sympy as s
        k=s.symbols('k',positive=True); i=k*(k-1)/4; j=i/k**2; w=(k-1)/(k+1); p=(k*k-1)/4
        self.assertEqual(s.simplify(p-w*(1+p)-(i-j-w*(i+j))),0)
        self.assertEqual(s.simplify(p-w*p-(i+j-w*(i-j))),0)
    def test_invalid(self):
        for kw in ({'length':0},{'lo':.8},{'direction':0},{'intensity':-1},{'gap':float('nan')}):
            with self.assertRaises(ValueError): Cavity(**kw)
        m=Cavity(); m.advance(1)
        for t in (0,20,float('nan')):
            with self.assertRaises(ValueError): m.advance(t)
    def test_varied_pulses(self):
        for kw in ({'intensity':.001},{'intensity':1},{'gap':2,'hi':1.5},{'direction':-1,'length':5}):
            m=Cavity(**kw); d=m.advance(m.length*.99)
            self.assertAlmostEqual(d['energy'],m.initial['energy'],places=10); self.assertAlmostEqual(d['momentum'],m.initial['momentum'],places=10)
            self.assertAlmostEqual(d['center'],m.initial['center']+d['time']*m.initial['momentum']/m.initial['energy'],places=10)

    def test_zero_total_momentum(self):
        m=Cavity(lo=.3,hi=.7,counter_intensity=.15); a=m.initial
        for t in (0,.4,1,2,5,10,19):
            d=m.advance(t); self.assertAlmostEqual(d['momentum'],0,places=11); self.assertAlmostEqual(d['center'],.5,places=11)
            self.assertAlmostEqual(d['energy'],a['energy'],places=11); self.assertAlmostEqual(d['left'],1-d['right'],places=11)
        self.assertGreater(d['right'],1); self.assertLess(d['left'],0)
    def test_material_coordinate_conservation(self):
        m=Cavity(counter_intensity=.08)
        for t in (0,.5,1.3,2,5,10,19):
            d=m.advance(t)
            self.assertAlmostEqual(d['left_material'],20,places=11); self.assertAlmostEqual(d['right_material'],20,places=11)
    def test_small_pulse(self):
        m=Cavity(intensity=1e-12); d=m.advance(19)
        self.assertGreater(d['radiation_energy'],0); self.assertAlmostEqual(d['radiation_energy']/m.initial['radiation_energy'],1,places=8)
    def test_initial_counter_radiation(self):
        m=Cavity(counter_intensity=.08)
        self.assertAlmostEqual(m.initial['radiation_energy'],.4*.23); self.assertAlmostEqual(m.initial['momentum'],.4*.07)
