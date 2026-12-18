"""Certified point-source arithmetic and geometry-to-mission pipeline.
Exact bounds for the declared static Newtonian/Yukawa model, not its validity.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from omega.r12 import rat, interval, Observation, infer, mission_screen

G = Q(66743, 10**15)  # nominal SI value, not a metrological uncertainty bound


def add(a,b): return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    p=[x*y for x in a for y in b]; return min(p),max(p)
def scale(a,x): return mul(a,(x,x))
def sub(a,b): return add(a,scale(b,-1))


def outward(a,bits):
    n=2**bits; l,h=a
    return Q((l*n).__floor__(),n),Q((h*n).__ceil__(),n)


def sqrt_bounds(x,bits):
    if x<=0: raise ValueError('positive squared distance required')
    n=2**bits; k=isqrt((x*n*n).__floor__())
    lo=Q(k,n); hi=lo if lo*lo==x else Q(k+1,n)
    if not lo: raise ValueError('distance unresolved at selected precision')
    return lo,hi


def exp_negative(x,bits):
    """Outward rational enclosure of exp(-x), x>=0; no floating transcendental."""
    if x<0: raise ValueError('nonnegative argument required')
    if x>=bits: return Q(0),Q(1,2**bits)  # e>2
    k=0
    while x>1: x/=2; k+=1
    term=total=Q(1); j=0
    while True:
        j+=1; term*=x/j; old=total; total+=(-1)**j*term
        if term<=Q(1,2**(bits+8)):
            a=outward((min(old,total),max(old,total)),bits+8); break
    for _ in range(k): a=outward((a[0]**2,a[1]**2),bits+8)
    return outward(a,bits)


def body(rows):
    out=[]
    for m,x in rows:
        m=rat(m); x=tuple(map(rat,x))
        if m<=0 or len(x)!=3: raise ValueError('positive point mass and 3D coordinates required')
        out.append((m,x))
    if not 1<=len(out)<=32: raise ValueError('1..32 point masses required')
    return tuple(out)


def response(a,b,length,activation,bits=64):
    """Bound net force on body a, potentials and unit-alpha activation derivative.
    Exact point masses, positions and range; no continuum discretization bound.
    """
    a,b=body(a),body(b); length,activation=rat(length),rat(activation)
    if length<=0 or not 0<=activation<=1 or type(bits)!=int or not 32<=bits<=128: raise ValueError('invalid range, activation or precision')
    f=[(Q(0),Q(0)) for _ in range(3)]; y=f.copy(); u=v=(Q(0),Q(0))
    for m,x in a:
        for n,z in b:
            d=tuple(j-i for i,j in zip(x,z)); lo,hi=sqrt_bounds(sum(t*t for t in d),bits)
            # r^-3(1+r/lambda)exp(-r/lambda) is decreasing for r>0.
            el=exp_negative(hi/length,bits)[0]; eh=exp_negative(lo/length,bits)[1]
            g=G*m*n; base=(g/hi**3,g/lo**3)
            correction=(g/hi**3*(1+hi/length)*el,g/lo**3*(1+lo/length)*eh)
            for i,t in enumerate(d):
                f[i]=add(f[i],scale(base,t)); y[i]=add(y[i],scale(correction,t*activation))
            u=add(u,(-g/lo,-g/hi)); v=add(v,(-g*eh/lo,-g*el/hi))
    return dict(newton=tuple(f),unit_alpha=tuple(y),newton_potential=u,activation_derivative=v,unit_alpha_potential=scale(v,activation),physical_success=False)


@dataclass(frozen=True)
class Condition:
    lab: str
    run: str
    condition: str
    onboard: tuple
    source: tuple
    activation: Q
    other_vertical: tuple
    observed: tuple

    def __post_init__(self):
        object.__setattr__(self,'onboard',body(self.onboard)); object.__setattr__(self,'source',body(self.source))
        object.__setattr__(self,'activation',rat(self.activation))
        for k in ('other_vertical','observed'): object.__setattr__(self,k,interval(getattr(self,k)))
        if not all(isinstance(s,str) and s.strip() for s in (self.lab,self.run,self.condition)) or not 0<=self.activation<=1: raise ValueError('invalid condition')


def model_observation(d,length,bits):
    x=response(d.onboard,d.source,length,d.activation,bits)
    # Round force bounds out to dyadic precision for R12 bounded input rationals.
    return Observation(d.lab,d.run,d.condition,outward(add(x['newton'][2],d.other_vertical),bits),outward(x['unit_alpha'][2],bits),d.observed)


def screen(train,holdout,mission,length,bound,target,bits=64):
    """Recompute observation and mission response from the same declared model.
    Vertical net force includes explicit other external force interval, not implicit gravity.
    """
    a,b=tuple(train),tuple(holdout)
    if not a or not b or len(a)+len(b)>16 or not all(isinstance(d,Condition) for d in a+b+(mission,)) or not 32<=bits<=96: raise ValueError('bounded geometry records required')
    if mission.condition in {d.condition for d in a+b}: raise ValueError('new mission condition required')
    signature=lambda d: (tuple(sorted(d.onboard)),tuple(sorted(d.source)),d.activation,d.other_vertical)
    if {signature(d) for d in a}&{signature(d) for d in b}: raise ValueError('training and holdout repeat identical model inputs')
    x,y=[model_observation(d,length,bits) for d in a],[model_observation(d,length,bits) for d in b]
    r=infer(x,y,bound); m=model_observation(mission,length,bits)
    return dict(regions=r,mission=mission_screen(r,m.baseline,m.response,target),physical_success=False)


def activation_cycle(a,b0,b1,length,alpha,s0,s1,bits=64):
    """Reversible rectangular cycle: switch activation at fixed geometry, translate,
    reverse activation, translate back. Work ON system, fixed alpha. No free energy.
    """
    alpha,s0,s1=map(rat,(alpha,s0,s1))
    if not 0<=s0<=1 or not 0<=s1<=1: raise ValueError('invalid activation')
    a,b0,b1=body(a),body(b0),body(b1)
    if tuple(m for m,_ in b0)!=tuple(m for m,_ in b1): raise ValueError('same source masses required')
    u=response(a,b0,length,0,bits)['activation_derivative']
    v=response(a,b1,length,0,bits)['activation_derivative']
    w=scale(sub(u,v),alpha*(s1-s0))
    return dict(net_activation_work=w,net_translation_work=scale(w,-1),closed_cycle_work=(Q(0),Q(0)),physical_success=False)


def scan_ranges(train,holdout,mission,lengths,bound,target,bits=64):
    """Finite preregistered range grid; never infer uniqueness beyond that grid."""
    a,b,lengths=tuple(train),tuple(holdout),tuple(map(rat,lengths))
    if not 1<=len(lengths)<=8 or len(set(lengths))!=len(lengths) or min(lengths)<=0:
        raise ValueError('bounded unique positive range grid required')
    rows=tuple((length,screen(a,b,mission,length,bound,target,bits)) for length in lengths)
    compatible=tuple(length for length,d in rows if any(r['holdout_compatible'] is not None for r in d['regions']))
    return dict(results=rows,compatible_ranges=compatible,unique_on_grid=len(compatible)==1,physical_success=False)
