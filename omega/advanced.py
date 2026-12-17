"""Scoped R2 numerical and exact screens. No inferred gravity mechanism."""
from dataclasses import dataclass
from fractions import Fraction
from math import exp, log, log1p, isfinite, fsum
import numpy as np
from scipy.linalg import expm
from omega.core import EARTH_MU, EARTH_R, positive, nonnegative


def log_yukawa_ratio(radius, altitude, length):
    """Log outward acceleration / Newtonian g for unit repulsive Yukawa strength.
    Uniform spherical source, point probe outside; finite range, SI. No new law.
    """
    positive(radius,length); nonnegative(altitude)
    x=radius/length; h=altitude/length
    if not isfinite(x+h) or x==0: raise ValueError('unsupported range')
    if x<.1:
        log_scaled=log1p(x*x/10+x**4/280+x**6/15120+x**8/1330560)-x
    else:
        log_scaled=log(1.5)+log((1-1/x)+(1+1/x)*exp(-2*x))-2*log(x)
    return log_scaled+log1p(x+h)-h


def yukawa_requirement(length, altitude=0., fraction=1.):
    positive(fraction)
    if fraction>1: raise ValueError('fraction exceeds one')
    return log(fraction)-log_yukawa_ratio(EARTH_R,altitude,length)


def deformation_bound(extent, altitude=0.):
    """Newtonian spherical Earth, positive masses, COM fixed and extent bounded.
    Bound on norm of finite-body mean acceleration minus point-COM acceleration.
    Taylor first-order term cancels, Hessian norm <=24 mu / r^4.
    """
    positive(extent); nonnegative(altitude)
    if extent>altitude: raise ValueError('body may intersect Earth')
    r=EARTH_R+altitude
    return 12*EARTH_MU*extent**2/(r-extent)**4


@dataclass(frozen=True)
class Datum:
    lab: str
    run: str
    distance: Fraction
    low: Fraction
    high: Fraction

    def __post_init__(self):
        if not self.lab.strip() or not self.run.strip(): raise ValueError('provenance required')
        for k in ('distance','low','high'):
            v=getattr(self,k)
            if not isinstance(v,(int,Fraction)) or isinstance(v,bool): raise ValueError('rational input required')
            v=Fraction(v)
            if max(v.numerator.bit_length(),v.denominator.bit_length())>256: raise ValueError('input too large')
            object.__setattr__(self,k,v)
        if self.distance<=0 or self.low>self.high: raise ValueError('invalid interval')


def exact_laws(train, holdout):
    """Exact interval feasibility for F=A/r^n, n=1..16, no refitting holdout."""
    train,holdout=tuple(train),tuple(holdout)
    all_rows=train+holdout
    if not train or not holdout or len(all_rows)>256 or not all(isinstance(d,Datum) for d in all_rows):
        raise ValueError('bounded data required')
    if {d.lab for d in train}&{d.lab for d in holdout} or len({(d.lab,d.run) for d in all_rows})!=len(all_rows):
        raise ValueError('declare disjoint labs and unique runs')
    if len({d.distance for d in train})<2 or not ({d.distance for d in holdout}-{d.distance for d in train}):
        raise ValueError('new distance required')
    out=[]
    for n in range(1,17):
        lo=max(d.low*d.distance**n for d in train); hi=min(d.high*d.distance**n for d in train)
        # Require every prediction interval from the training parameter range to be contained in holdout.
        valid=lo<=hi
        compatible=valid and max(lo,*(d.low*d.distance**n for d in holdout))<=min(hi,*(d.high*d.distance**n for d in holdout))
        robust=valid and all(d.low*d.distance**n<=lo<=hi<=d.high*d.distance**n for d in holdout)
        out.append((n,lo,hi,compatible,robust))
    return tuple(out)


def thermal_network(T, capacity, links, ambient, cooling, power, dt):
    """Exact constant-coefficient heat-network propagation via matrix exponential.
    Returns temperatures and energy residual including integrated ambient heat.
    """
    T,C,h,P=(np.asarray(a,float) for a in (T,capacity,cooling,power)); L=np.asarray(links,float)
    n=T.size
    positive(ambient,dt)
    if not 1<=n<=64 or any(a.shape!=(n,) for a in (T,C,h,P)) or L.shape!=(n,n): raise ValueError('invalid shapes')
    if not all(np.isfinite(a).all() for a in (T,C,h,P,L)) or min(T)<=0 or min(C)<=0 or min(h)<0 or min(P)<0 or L.min()<0 or not np.array_equal(L,L.T) or np.any(np.diag(L)!=0): raise ValueError('invalid thermal parameters')
    A=np.zeros((n+2,n+2)); A[:n,:n]=(L-np.diag(L.sum(axis=1)+h))/C[:,None]
    A[:n,n]=(P+h*ambient)/C; A[n+1,:n]=h; A[n+1,n]=-ambient*sum(h)
    y=expm(A*dt)@np.r_[T,1.,0.]; residual=float(C@(y[:n]-T)-sum(P)*dt+y[-1])
    if not np.isfinite(y).all() or min(y[:n])<=0 or abs(residual)>1e-8*max(1.,abs(C@T),sum(P)*dt,abs(y[-1])): raise ArithmeticError('thermal ledger failed')
    return y[:n],float(y[-1]),residual


def nonlinear_step(q,v,dt,mass,damping,stiffness,quartic,drive):
    """One convex Duffing coordinate, discrete gradient; internal deformation only."""
    from scipy.optimize import brentq
    positive(dt,mass,stiffness); nonnegative(damping,quartic)
    if not all(map(isfinite,(q,v,drive))): raise ValueError('nonfinite state')
    def grad(x): return stiffness*(x+q)/2+quartic*(x+q)*(x*x+q*q)/4
    def f(x): return 2*mass*((x-q)/dt-v)/dt+damping*(x-q)/dt+grad(x)-drive
    span=max(1e-9,abs(q),abs(v*dt),abs(drive)*dt*dt/mass)
    for _ in range(64):
        if f(q-span)<=0<=f(q+span): break
        span*=2
    else: raise ArithmeticError('could not bracket step')
    x=brentq(f,q-span,q+span,xtol=1e-15,rtol=1e-14); vm=(x-q)/dt; vn=2*vm-v
    E=lambda z,w: mass*w*w/2+stiffness*z*z/2+quartic*z**4/4
    work=dt*drive*vm; heat=dt*damping*vm*vm; residual=E(x,vn)-E(q,v)-work+heat
    if not all(map(isfinite,(x,vn,work,heat,residual))) or abs(residual)>1e-8*max(1e-12,E(x,vn),E(q,v),abs(work),heat): raise ArithmeticError('mechanical ledger failed')
    return x,vn,work,heat


def gate(evidence, *, synthetic=True):
    """Fail-closed checklist, never certifies actual physical success."""
    required=('complete_boundary','external_reaction','onboard_energy','stable_hover','calibrated_force','artifact_controls','independent_replication','safe_return')
    if type(synthetic) is not bool or not isinstance(evidence,dict) or set(evidence)-set(required) or any(type(v) is not bool for v in evidence.values()): raise ValueError('invalid evidence checklist')
    missing=tuple(k for k in required if evidence.get(k) is not True)
    return {'missing':missing,'eligible_for_independent_review':not synthetic and not missing,'physical_success':False}
