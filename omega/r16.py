"""Bounded nonspherical density, cross-kernel discovery and explicit actuator budget.
Conditional classical models only, no experimentally established coupling or lift.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from omega.r14 import Cell, rat, box, add, mul, root, exp_bound, G
from omega.r15 import vertices, Pack, Stage, budget

ZERO=(Q(0),Q(0))


def geometry(cells, depth=0):
    """Piecewise uniform rectangular volumes; exact mass-preserving bisection.
    For degenerate axes, the corresponding measure is uniform on remaining axes.
    """
    cells=tuple(cells)
    if not 1<=len(cells)<=64 or not all(isinstance(c,Cell) for c in cells) or type(depth)!=int or not 0<=depth<=6 or len(cells)*2**depth>64:
        raise ValueError('bounded density geometry required')
    for _ in range(depth):
        children=[]
        for c in cells:
            i=max(range(3),key=lambda j:c.axes[j][1]-c.axes[j][0]); l,h=c.axes[i]
            if l==h: children.append(c); continue
            mid=(l+h)/2
            for edge in ((l,mid),(mid,h)):
                axes=list(c.axes); axes[i]=edge; children.append(Cell(c.mass/2,tuple(axes)))
        cells=tuple(children)
    return cells


def translate(cells,zlo,zhi):
    """Union support over a declared vertical translation interval."""
    return tuple(Cell(c.mass,c.axes[:2]+((c.axes[2][0]+zlo,c.axes[2][1]+zhi),)) for c in cells)


def kernel(a,b,kind,bits=64):
    """Force vector and potential enclosures for positive cell measures.
    kind=('power',n), n=1..4, or ('yukawa',length); SI reference length 1 m.
    """
    a,b=geometry(a),geometry(b)
    if type(kind)!=tuple or len(kind)!=2 or kind[0] not in ('power','yukawa') or type(bits)!=int or not 32<=bits<=96:
        raise ValueError('invalid kernel')
    mode,k=kind
    if mode=='power':
        if type(k)!=int or not 1<=k<=4: raise ValueError('invalid inverse power')
    else:
        k=rat(k)
        if k<=0: raise ValueError('positive range required')
    F=[ZERO]*3; U=ZERO
    for u in a:
        for v in b:
            d=[(j[0]-i[1],j[1]-i[0]) for i,j in zip(u.axes,v.axes)]
            lo=root(sum(0 if l<=0<=h else min(l*l,h*h) for l,h in d),bits)[0]
            hi=root(sum(max(l*l,h*h) for l,h in d),bits)[1]
            if lo<=0: raise ValueError('supports not provably separated')
            g=G*u.mass*v.mass
            if mode=='power':
                radial=(g*k/hi**(k+2),g*k/lo**(k+2)); energy=(-g/lo**k,-g/hi**k)
            else:
                el=exp_bound(hi/k,bits)[0]; eh=exp_bound(lo/k,bits)[1]
                radial=(g*(1+hi/k)*el/hi**3,g*(1+lo/k)*eh/lo**3); energy=(-g*eh/lo,-g*el/hi)
            F=[add(x,mul(radial,y)) for x,y in zip(F,d)]; U=add(U,energy)
    return tuple(F),U


def term_check(term):
    if type(term)!=tuple or len(term)!=2 or type(term[1])!=int or not 1<=term[1]<=3: raise ValueError('invalid activation term')
    kind=term[0]
    if type(kind)!=tuple or len(kind)!=2 or kind[0] not in ('power','yukawa'): raise ValueError('invalid kernel')
    if kind[0]=='power' and (type(kind[1])!=int or not 1<=kind[1]<=4): raise ValueError('invalid inverse power')
    if kind[0]=='yukawa' and rat(kind[1])<=0: raise ValueError('invalid range')
    return term


def force(a,b,activation,terms,c,bits=64):
    a,b=geometry(a),geometry(b); s,t=box(activation); terms,c=tuple(terms),tuple(map(rat,c))
    if not 0<=s<=t<=1 or len(terms)!=len(c) or len(terms)>2 or len(set(terms))!=len(terms): raise ValueError('invalid model')
    f=list(kernel(a,b,('power',1),bits)[0]); derivative=ZERO
    for term,v in zip(terms,c):
        kind,p=term_check(term); g,U=kernel(a,b,kind,bits)
        f=[add(x,mul(y,mul((s**p,t**p),(v,v)))) for x,y in zip(f,g)]
        derivative=add(derivative,mul(U,mul((p*s**(p-1),p*t**(p-1)),(v,v))))
    return tuple(f),derivative


@dataclass(frozen=True)
class Record:
    lab: str
    condition: str
    a: tuple
    b: tuple
    activation: Q
    observed: tuple
    def __post_init__(self):
        if not all(isinstance(x,str) and x.strip() for x in (self.lab,self.condition)): raise ValueError('provenance required')
        for k in ('a','b'): object.__setattr__(self,k,geometry(getattr(self,k)))
        object.__setattr__(self,'activation',rat(self.activation)); object.__setattr__(self,'observed',box(self.observed))
        if not 0<=self.activation<=1: raise ValueError('invalid activation')


def discover(train,holdout,library,bound,bits=64):
    """Zero-to-two generated terms across non-spherical geometries; exact polytopes.
    Only joint robust subsets are returned as robust, not empirical certification.
    """
    a,b,library=tuple(train),tuple(holdout),tuple(map(term_check,library)); bound=rat(bound)
    if not a or not b or len(a)+len(b)>12 or not all(isinstance(d,Record) for d in a+b) or not 1<=len(library)<=8 or len(set(library))!=len(library) or bound<=0: raise ValueError('bounded search required')
    sig=lambda d:(tuple(sorted((c.mass,c.axes) for c in d.a)),tuple(sorted((c.mass,c.axes) for c in d.b)),d.activation)
    if {d.lab for d in a}&{d.lab for d in b} or len({d.condition for d in a+b})!=len(a+b) or {sig(d) for d in a}&{sig(d) for d in b}: raise ValueError('disjoint observations required')
    if sum(len(d.a)*len(d.b) for d in a+b)*(1+len(library))>20000: raise ValueError('pair budget exceeded')
    data=[]
    for d in a+b:
        base=kernel(d.a,d.b,('power',1),bits)[0][2]
        features=tuple(mul(kernel(d.a,d.b,kind,bits)[0][2],(d.activation**p,)*2) for kind,p in library)
        data.append((base,features,d.observed))
    out=[]
    for k in range(min(2,len(library))+1):
        for ids in combinations(range(len(library)),k):
            for signs in product((-1,1),repeat=k):
                limits=[(tuple(Q(s if j==i else 0) for j in range(k)),bound if s==1 else Q(0)) for i in range(k) for s in (-1,1)]
                def rows(records,robust):
                    out=[]
                    for (bl,bh),features,(l,h) in records:
                        v=[mul(features[i],(s,s)) for i,s in zip(ids,signs)]
                        lo=tuple(x[0] for x in v); hi=tuple(x[1] for x in v)
                        out.extend(((hi,h-bh),(tuple(-x for x in lo),bl-l)) if robust else ((lo,h-bl),(tuple(-x for x in hi),bh-l)))
                    return out
                outer=limits+rows(data[:len(a)],False); tr=vertices(outer,k)
                if not tr: continue
                co=vertices(outer+rows(data[len(a):],False),k)
                if not co: continue
                ro=vertices(limits+rows(data,True),k)
                signed=lambda vs:tuple(tuple(v*s for v,s in zip(x,signs)) for x in vs)
                out.append(dict(terms=tuple(library[i] for i in ids),training=signed(tr),compatible=signed(co),robust=signed(ro),physical_success=False))
    return tuple(out)


@dataclass(frozen=True)
class Authority:
    route: str
    force_limit: Q
    watts_per_newton: Q
    idle_power: Q
    def __post_init__(self):
        for k in ('force_limit','watts_per_newton','idle_power'): object.__setattr__(self,k,rat(getattr(self,k)))
        if self.route not in ('none','internal','manufactured','natural_field') or min(self.force_limit,self.watts_per_newton,self.idle_power)<0: raise ValueError('invalid authority')


def profile(a,b,pack,dry_mass,terms,c,delta,s,tr,tm,th,auxiliary,authority,bits=64):
    """Five-stage cubic vertical motion, explicit missing control authority and load.
    Force source fixed outside vehicle. Authority is a declared model, not verified.
    No regeneration; adiabatic lumped heating; all nonzero residual axes need control.
    """
    a,b=geometry(a),geometry(b); terms,c=tuple(terms),tuple(c)
    dry_mass,delta,s,tr,tm,th,auxiliary=map(rat,(dry_mass,delta,s,tr,tm,th,auxiliary))
    if not isinstance(pack,Pack) or not isinstance(authority,Authority) or min(dry_mass,delta,tr,tm,th)<=0 or not 0<=s<=1 or auxiliary<0: raise ValueError('invalid mission')
    mass=dry_mass+pack.mass
    if sum(x.mass for x in a)!=mass: raise ValueError('geometry must include complete onboard mass')
    vmax=3*delta/(2*tm); amax=6*delta/tm**2
    stages=[]; required=[]
    def stage(geom,activation,t,srate,speed,accel):
        f,d=force(geom,b,activation,terms,c,bits)
        # L1 norm is a conservative upper bound for the required 3D control force.
        need=sum(max(map(abs,x)) for x in f)+mass*accel
        required.append(need)
        # Additional actuator consumption plus worst-case mechanical and activation work.
        peak=need*(authority.watts_per_newton+speed)+max(map(abs,d))*srate
        peak=Q((peak*2**40).__ceil__(),2**40)
        stages.append(Stage(t,peak*t,peak,auxiliary+authority.idle_power,peak*t))
    stage(a,(0,s),tr,s/tr,0,0)
    moving=translate(a,0,delta); final=translate(a,delta,delta)
    stage(moving,(s,s),tm,0,vmax,amax)
    stage(final,(s,s),th,0,0,0)
    stage(moving,(s,s),tm,0,vmax,amax)
    stage(a,(0,s),tr,s/tr,0,0)
    result=budget(pack,dry_mass,stages); need=max(required)
    route_ok=need==0 or authority.route=='natural_field'
    control_ok=route_ok and need<=authority.force_limit
    return dict(result,required_force_upper=need,stages=tuple(stages),route_ok=route_ok,control_ok=control_ok,conditional_profile_budget=result['conditional_budget'] and control_ok,actuator_verified=False,physical_success=False)


def validated_profile(train,holdout,library,bound,a,b,pack,dry_mass,terms,c,params,bits=64):
    """Replay selected model on both splits, require complete mass in mission geometry.
    No claim of independent lab authentication or validated physical actuator.
    """
    train,holdout,terms,c=tuple(train),tuple(holdout),tuple(terms),tuple(map(rat,c))
    options=discover(train,holdout,library,bound,bits)
    if len(terms)!=len(c) or any(abs(v)>rat(bound) for v in c) or not any(x['terms']==terms and x['robust'] for x in options):
        return dict(evidence_ok=False,conditional_profile_budget=False,physical_success=False)
    for d in train+holdout:
        f,_=force(d.a,d.b,(d.activation,d.activation),terms,c,bits)
        if not d.observed[0]<=f[2][0]<=f[2][1]<=d.observed[1]:
            return dict(evidence_ok=False,conditional_profile_budget=False,physical_success=False)
    return dict(profile(a,b,pack,dry_mass,terms,c,*params,bits=bits),evidence_ok=True)
