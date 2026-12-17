"""R4 scoped reference models and replayable candidate proposals; no lift claim."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import isfinite, sqrt, pi
import numpy as np

C = 299792458.
MU0 = 4*pi*1e-7


def kerr_orbit(mu, r, spin):
    """Equatorial timelike circular Kerr geodesic, signed spin, SI coordinate time.
    Kerr vacuum black-hole control, not a model of Earth's multipoles.
    """
    if not all(map(isfinite,(mu,r,spin))) or min(mu,r)<=0 or abs(spin)>1:
        raise ValueError('invalid Kerr parameters')
    u=mu/C**2/r
    if not 0<u<1/(1+sqrt(1-spin**2)):
        raise ValueError('outside exterior')
    t=spin*u**1.5
    d=1-3*u+2*t
    if d<=0: raise ValueError('not a timelike circular orbit')
    w=sqrt(mu/r**3)/(1+t)
    rad=w*w*(1-6*u+8*t-3*spin**2*u*u)
    vert=w*w*(1-4*t+3*spin**2*u*u)
    # Stable expression for Omega - vertical epicyclic frequency.
    nodal=w*(4*t-3*spin**2*u*u)/(1+sqrt(vert/(w*w))) if vert>=0 else None
    return dict(omega=w,radial_squared=rad,vertical_squared=vert,
                clock=sqrt(d)/(1+t),energy=(1-2*u+t)/sqrt(d),
                nodal_rate=nodal,stable=rad>0 and vert>0)


def loop_field(radius, current, points, segments=256):
    """Biot-Savart quadrature for one circular filament in xy plane, SI.
    Reject near-wire points; no conductor cross section or self-inductance.
    """
    p=np.asarray(points,float)
    if not all(map(isfinite,(radius,current))) or radius<=0 or type(segments) is not int or not 32<=segments<=8192 or p.ndim!=2 or p.shape[1]!=3 or not 1<=len(p)<=256 or not np.isfinite(p).all():
        raise ValueError('invalid loop geometry')
    dist=np.hypot(np.hypot(p[:,0],p[:,1])-radius,p[:,2])
    if min(dist)<radius*8/segments: raise ValueError('near filament: refine or use finite conductor')
    t=np.arange(segments)*2*pi/segments
    xyz=radius*np.stack((np.cos(t),np.sin(t),np.zeros_like(t)),axis=1)
    dl=radius*2*pi/segments*np.stack((-np.sin(t),np.cos(t),np.zeros_like(t)),axis=1)
    dr=p[:,None,:]-xyz
    out=MU0*current/(4*pi)*np.sum(np.cross(dl,dr)/np.linalg.norm(dr,axis=2)[:,:,None]**3,axis=1)
    if not np.isfinite(out).all(): raise ArithmeticError('nonfinite field')
    return out


@dataclass(frozen=True)
class Reservoir:
    capacity: float
    remaining: float
    discharge_eff: float = .9
    charge_eff: float = .8

    def __post_init__(self):
        if not all(map(isfinite,(self.capacity,self.remaining,self.discharge_eff,self.charge_eff))) or not 0<=self.remaining<=self.capacity or self.capacity<=0 or not 0<self.discharge_eff<=1 or not 0<self.charge_eff<=1:
            raise ValueError('invalid reservoir')

    def exchange(self, work):
        """Signed terminal work: positive delivered to device, negative returned.
        Reject unavailable energy; excess recovered energy is dumped as heat.
        """
        if not isfinite(work): raise ValueError('finite work required')
        if work>=0:
            used=work/self.discharge_eff
            if used>self.remaining: raise ValueError('onboard energy exhausted')
            left=self.remaining-used
        else:
            left=min(self.capacity,self.remaining-work*self.charge_eff)
        heat=self.remaining-left-work
        if heat < -1e-12*max(1.,abs(work),self.capacity): raise ArithmeticError('reservoir ledger')
        return Reservoir(self.capacity,left,self.discharge_eff,self.charge_eff),heat


def rat(x):
    if type(x) not in (int,Q): raise ValueError('exact rational required')
    a=Q(x)
    if max(a.numerator.bit_length(),a.denominator.bit_length())>128: raise ValueError('oversized rational')
    return a


def row(r,s,terms):
    return [r**n*s**m for n,m in terms]


def solve_exact(A,b):
    """Overdetermined rational elimination; reject rank deficiency or mismatch."""
    n=len(A[0]); a=[list(r)+[v] for r,v in zip(A,b)]; k=0
    for col in range(n):
        pivot=next((i for i in range(k,len(a)) if a[i][col]),None)
        if pivot is None: return None
        a[k],a[pivot]=a[pivot],a[k]; d=a[k][col]; a[k]=[v/d for v in a[k]]
        for i in range(len(a)):
            if i!=k:
                d=a[i][col]; a[i]=[x-d*y for x,y in zip(a[i],a[k])]
        k+=1
    if any(r[-1] for r in a[n:]): return None
    return tuple(r[-1] for r in a[:n])


def discover(train,holdout,library=((-2,0),(-2,1),(-1,0),(-1,1),(0,0),(0,1),(0,2)),max_terms=3):
    """Exact sparse monomial search on normalized coordinates r,s and force.
    Each record (lab, run, r, s, force) is exact synthetic data, not a measurement.
    Coefficients fitted on train only; held-out labs/conditions must be distinct.
    """
    train,holdout,library=tuple(train),tuple(holdout),tuple(library)
    if not train or not holdout or len(train)+len(holdout)>32 or not 1<=len(library)<=12 or type(max_terms) is not int or not 1<=max_terms<=min(3,len(library)):
        raise ValueError('bounded search required')
    if any(type(t) is not tuple or len(t)!=2 or any(type(x) is not int for x in t) or not -8<=t[0]<=8 or not 0<=t[1]<=4 for t in library) or len(set(library))!=len(library): raise ValueError('invalid term library')
    def parse(data):
        out=[]
        for lab,run,r,s,f in data:
            if not isinstance(lab,str) or not isinstance(run,str) or not lab.strip() or not run.strip(): raise ValueError('provenance required')
            r,s,f=map(rat,(r,s,f))
            if r<=0 or not 0<=s<=1: raise ValueError('invalid coordinates')
            out.append((lab,run,r,s,f))
        return out
    a,b=parse(train),parse(holdout)
    if {d[0] for d in a}&{d[0] for d in b} or len({d[:2] for d in a+b})!=len(a+b) or {d[2:4] for d in a}&{d[2:4] for d in b}: raise ValueError('disjoint labs and conditions required')
    results=[]; tried=0
    for k in range(1,max_terms+1):
        for terms in combinations(library,k):
            tried+=1
            coef=solve_exact([row(r,s,terms) for _,_,r,s,_ in a],[f for *_,f in a])
            if coef is None or any(c==0 for c in coef): continue
            if all(sum(c*v for c,v in zip(coef,row(r,s,terms)))==f for _,_,r,s,f in b): results.append((terms,coef))
    return {'candidates':tuple(results),'tested':tried,'physical_success':False}
