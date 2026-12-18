"""Finite-source force controls and exact conditional coupling feasibility.
Newtonian point quadrature plus a hypothetical reciprocal Yukawa correction.
No physical lift, gravity modification or experimental validation claim.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isfinite
import numpy as np

G = 6.67430e-11


def body(mass, position):
    m, x = np.asarray(mass, float), np.asarray(position, float)
    if m.ndim != 1 or not 1 <= len(m) <= 512 or x.shape != (len(m), 3) or not np.isfinite(m).all() or not np.isfinite(x).all() or min(m) <= 0 or not isfinite(float(sum(m))):
        raise ValueError('bounded positive finite mass distribution required')
    return m, x


def finite_response(mass_a, pos_a, mass_b, pos_b, length, activation=1.):
    """SI interaction of two finite point quadratures (no within-body forces).
    U = -G ma mb/r * (1 + alpha*activation*exp(-r/length)).
    Returns Newtonian and unit-alpha response separately. Alpha is hypothetical.
    Prescribed constant activation, no activation work or time-dependent source model.
    """
    a,x = body(mass_a,pos_a); b,y = body(mass_b,pos_b)
    if not isfinite(length) or length <= 0 or not isfinite(activation) or not 0 <= activation <= 1:
        raise ValueError('invalid range or activation')
    d = y[None,:,:]-x[:,None,:]; r = np.linalg.norm(d,axis=2)
    if not np.isfinite(r).all() or np.any(r <= 0): raise ValueError('disjoint finite source points required')
    with np.errstate(over='ignore',under='ignore',invalid='ignore',divide='ignore'):
        u = r/length
        # For u beyond 750 the representable correction is negligible at ordinary scales.
        z = np.minimum(u,750.)
        attenuation = np.exp(-z); attenuation[u>750] = 0.
        potential = -G*a[:,None]*b[None,:]/r
        pair = (-potential/r)[...,None]*(d/r[...,None])
        response = pair*(activation*(1+z)*attenuation)[...,None]
        uy = potential*activation*attenuation
    def ledger(f,e):
        fa = f.sum(axis=1); fb = (-f).sum(axis=0)
        neta,netb = fa.sum(axis=0),fb.sum(axis=0)
        torque = np.cross(x,fa).sum(axis=0)+np.cross(y,fb).sum(axis=0)
        result = dict(force_a=neta,force_b=netb,com_accel_a=neta/sum(a),force_residual=neta+netb,torque_residual=torque,potential=float(e.sum()))
        if not all(np.isfinite(v).all() for v in result.values()): raise ArithmeticError('unsupported interaction scale')
        return result
    return dict(newton=ledger(pair,potential),unit_alpha=ledger(response,uy),physical_success=False)


def rat(x):
    if type(x) not in (int,Q): raise ValueError('exact rational input required')
    x=Q(x)
    if max(x.numerator.bit_length(),x.denominator.bit_length())>128: raise ValueError('input too large')
    return x


def interval(x):
    x=tuple(map(rat,x))
    if len(x)!=2 or x[0]>x[1]: raise ValueError('ordered interval required')
    return x


@dataclass(frozen=True)
class Observation:
    lab: str
    run: str
    condition: str
    baseline: tuple
    response: tuple
    observed: tuple

    def __post_init__(self):
        if not all(isinstance(x,str) and x.strip() for x in (self.lab,self.run,self.condition)):
            raise ValueError('declared provenance required')
        for k in ('baseline','response','observed'):
            object.__setattr__(self,k,interval(getattr(self,k)))


def clip(region,a,b):
    """Intersect alpha interval with a*alpha <= b; exact arithmetic."""
    if region is None: return None
    lo,hi=region
    if a>0: hi=min(hi,b/a)
    elif a<0: lo=max(lo,b/a)
    elif b<0: return None
    return (lo,hi) if lo<=hi else None


def restrict(region,rows,sign,robust):
    for d in rows:
        bl,bh=d.baseline; rl,rh=d.response; yl,yh=d.observed
        if sign<0: rl,rh=rh,rl
        if robust:
            region=clip(region,-rl,bl-yl)
            region=clip(region,rh,yh-bh)
        else:
            region=clip(region,rl,yh-bl)
            region=clip(region,-rh,bh-yl)
    return region


def infer(train,holdout,bound):
    """Exact bounded scalar alpha inference with independent interval boxes.
    Train-compatible region fixed first. Held-out compatibility is existential;
    robust region requires ALL baseline/response realizations fit holdout.
    Input intervals must be independently justified; no statistical confidence.
    """
    a,b=tuple(train),tuple(holdout); bound=rat(bound)
    if not a or not b or len(a)+len(b)>64 or bound<=0 or not all(isinstance(d,Observation) for d in a+b): raise ValueError('bounded observations required')
    if {d.lab for d in a}&{d.lab for d in b} or {d.condition for d in a}&{d.condition for d in b} or len({(d.lab,d.run) for d in a+b})!=len(a+b): raise ValueError('disjoint labs and conditions required')
    out=[]
    for sign,domain in ((-1,(-bound,Q(0))),(1,(Q(0),bound))):
        tr=restrict(domain,a,sign,False)
        comp=restrict(tr,b,sign,False); robust=restrict(tr,b,sign,True)
        joint=restrict(robust,a,sign,True)
        out.append(dict(sign=sign,training=tr,holdout_compatible=comp,holdout_robust=robust,joint_robust=joint,all_training_robust=tr is not None and robust==tr))
    return tuple(out)


def mission_screen(regions,baseline,response,target):
    """Conditional upward force >= target for all supplied force uncertainties.
    Uses jointly training/held-out robust regions only; no energy, source realization or hover claim.
    """
    bl,bh=interval(baseline); rl,rh=interval(response); target=rat(target)
    if target<=0: raise ValueError('positive target required')
    out=[]
    for d in regions:
        sign=d['sign']; region=d['joint_robust']
        if sign not in (-1,1): raise ValueError('invalid sign')
        if region is not None:
            region=interval(region)
            if sign<0 and region[1]>0 or sign>0 and region[0]<0: raise ValueError('region sign mismatch')
        slope=rh if sign<0 else rl
        out.append(clip(region,-slope,bl-target))
    return dict(conditional_force_regions=tuple(out),force_feasible=any(x is not None for x in out),physical_success=False)
