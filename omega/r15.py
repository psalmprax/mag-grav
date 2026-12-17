"""Density-specific exterior bounds, mixed coupling search and onboard budgets.
Prescribed weak-field models only; no physical success or new law claim.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from omega.r14 import rat, box, add, mul, exp_bound, G


def scale(a,x): return mul(a,(x,x))


@dataclass(frozen=True)
class Layer:
    mass: Q
    inner: Q
    outer: Q
    def __post_init__(self):
        for k in ('mass','inner','outer'): object.__setattr__(self,k,rat(getattr(self,k)))
        if self.mass<=0 or not 0<=self.inner<=self.outer: raise ValueError('invalid radial layer')

    def moment(self,k):
        """Mean radius**(2k) for uniform volume layer or zero-width shell."""
        l,h=self.inner,self.outer
        if l==h: return h**(2*k)
        return Q(3,2*k+3)*(h**(2*k+3)-l**(2*k+3))/(h**3-l**3)


def exterior(layers,probe,distance,length,bits=64):
    """Exact rational enclosure for spherical layers and an exterior point probe.
    Unit attractive Yukawa potential and radial force; outward positive.
    Uniform volume density per nonzero-width layer, thin shells otherwise.
    """
    layers=tuple(layers); probe,distance,length=map(rat,(probe,distance,length))
    if not 1<=len(layers)<=16 or not all(isinstance(v,Layer) for v in layers) or min(probe,distance,length)<=0 or type(bits)!=int or not 32<=bits<=96: raise ValueError('invalid source or precision')
    if distance<=max(v.outer for v in layers) or max(v.outer for v in layers)>8*length: raise ValueError('outside bounded exterior domain')
    mass=sum(v.mass for v in layers); x=distance/length
    attenuation=exp_bound(x,bits); total=(Q(0),Q(0))
    for v in layers:
        z=v.outer/length; k=0; partial=Q(0)
        while True:
            partial+=v.moment(k)/length**(2*k)/factorial(2*k+1)
            ratio=z*z/Q((2*k+4)*(2*k+5))
            if ratio<1:
                tail=z**(2*k+2)/factorial(2*k+3)/(1-ratio)
                if tail<=Q(1,2**(bits+8)): break
            k+=1
            if k>128: raise ArithmeticError('series budget exceeded')
        total=add(total,scale((partial,partial+tail),v.mass))
    kernel=mul(total,attenuation)
    un=-G*probe*mass/distance; fn=un/distance
    return dict(newton=(fn,fn),potential=(un,un),unit_force=scale(kernel,-G*probe*(1+x)/distance**2),unit_potential=scale(kernel,-G*probe/distance),physical_success=False)


def inverse_cube(layers,probe,distance,bits=64):
    """Exterior inverse-cube pair potential with fixed SI reference length 1 m.
    Hypothetical central kernel, independently bounded angular-moment series.
    """
    layers=tuple(layers); probe,distance=map(rat,(probe,distance))
    base=exterior(layers,probe,distance,distance,bits)
    U=F=(Q(0),Q(0))
    for layer in layers:
        q=(layer.outer/distance)**2; v=w=Q(0)
        for k in range(129):
            m=layer.moment(k)/distance**(2*k); v+=m; w+=(2*k+3)*m
            tail=q**(k+1)/(1-q); ft=tail*(2*k+5+2*q/(1-q))
            if ft<=Q(1,2**(bits+8)): break
        U=add(U,scale((v,v+tail),layer.mass)); F=add(F,scale((w,w+ft),layer.mass))
    return dict(base,unit_potential=scale(U,-G*probe/distance**3),unit_force=scale(F,-G*probe/distance**4))


def kernel(layers,probe,distance,kind,bits):
    return inverse_cube(layers,probe,distance,bits) if kind=='inverse_cube' else exterior(layers,probe,distance,kind,bits)


@dataclass(frozen=True)
class Datum:
    lab: str
    condition: str
    distance: Q
    activation: Q
    measured: tuple
    def __post_init__(self):
        if not all(isinstance(v,str) and v.strip() for v in (self.lab,self.condition)): raise ValueError('declared provenance required')
        for k in ('distance','activation'): object.__setattr__(self,k,rat(getattr(self,k)))
        object.__setattr__(self,'measured',box(self.measured))
        if self.distance<=0 or not 0<=self.activation<=1: raise ValueError('invalid condition')


def vertices(rows,k):
    """All vertices of a bounded polytope in dimension zero, one or two."""
    if not k: return ((),) if all(b>=0 for _,b in rows) else ()
    result=set()
    for selected in combinations(rows,k):
        if k==1:
            (a,),b=selected[0]
            if not a: continue
            x=(b/a,)
        else:
            (a,b),c=selected[0]; (d,e),f=selected[1]; det=a*e-b*d
            if not det: continue
            x=((c*e-b*f)/det,(a*f-c*d)/det)
        if all(sum(u*v for u,v in zip(a,x))<=b for a,b in rows): result.add(x)
    return tuple(sorted(result))


def discover(layers,probe,train,holdout,lengths,bound,bits=64):
    """Enumerate zero to two Yukawa or inverse-cube potential terms, p=1,2.
    Exact interval outer and robust inner coefficient regions, fixed training split.
    Terms with zero coefficients may overlap; this is bounded model generation.
    """
    layers=tuple(layers); a,b=tuple(train),tuple(holdout); lengths=tuple(map(rat,lengths)); bound=rat(bound)
    if not a or not b or len(a)+len(b)>12 or not all(isinstance(d,Datum) for d in a+b) or not 1<=len(lengths)<=3 or min(lengths)<=0 or len(set(lengths))!=len(lengths) or bound<=0: raise ValueError('bounded search required')
    if {d.lab for d in a}&{d.lab for d in b} or len({d.condition for d in a+b})!=len(a+b) or {(d.distance,d.activation) for d in a}&{(d.distance,d.activation) for d in b}: raise ValueError('disjoint observations required')
    library=tuple(product(lengths+('inverse_cube',),(1,2)))
    data=[]
    for d in a+b:
        e={l:kernel(layers,probe,d.distance,l,bits) for l in lengths+('inverse_cube',)}
        base=e[lengths[0]]['newton'][0]
        data.append((tuple(scale(e[l]['unit_force'],d.activation**p) for l,p in library), (d.measured[0]-base,d.measured[1]-base)))
    out=[]
    for k in range(3):
        for support in combinations(range(len(library)),k):
            for signs in product((-1,1),repeat=k):
                # Nonnegative magnitudes, one sign orthant at a time.
                limits=[(tuple(Q(s if j==i else 0) for j in range(k)),bound if s==1 else Q(0)) for i in range(k) for s in (-1,1)]
                def constraints(records,robust):
                    out=[]
                    for features,(l,h) in records:
                        v=[scale(features[i],s) for i,s in zip(support,signs)]
                        lo=tuple(x[0] for x in v); hi=tuple(x[1] for x in v)
                        out.extend(((hi if robust else lo,h),(tuple(-x for x in (lo if robust else hi)),-l)))
                    return out
                outer=limits+constraints(data[:len(a)],False)
                tr=vertices(outer,k)
                if not tr: continue
                co=vertices(outer+constraints(data[len(a):],False),k)
                if not co: continue
                robust=vertices(limits+constraints(data,True),k)
                signed=lambda vs:tuple(tuple(v*s for v,s in zip(x,signs)) for x in vs)
                out.append(dict(terms=tuple(library[i] for i in support),training=signed(tr),compatible=signed(co),robust=signed(robust),physical_success=False))
    return tuple(out)


@dataclass(frozen=True)
class Pack:
    mass: Q
    specific_energy: Q
    stored: Q
    reserve: Q
    peak: Q
    efficiency: Q
    heat_capacity: Q
    thermal_margin: Q
    def __post_init__(self):
        for k in self.__dataclass_fields__: object.__setattr__(self,k,rat(getattr(self,k)))
        if min(self.mass,self.specific_energy,self.peak,self.heat_capacity,self.thermal_margin)<=0 or not 0<=self.reserve<=self.stored<=self.mass*self.specific_energy or not 0<self.efficiency<=1: raise ValueError('invalid pack limits')


@dataclass(frozen=True)
class Stage:
    duration: Q
    delivered_work_upper: Q
    delivered_peak: Q
    auxiliary_power: Q
    heat_upper: Q
    def __post_init__(self):
        for k in self.__dataclass_fields__: object.__setattr__(self,k,rat(getattr(self,k)))
        if self.duration<=0 or min(self.delivered_work_upper,self.delivered_peak,self.auxiliary_power,self.heat_upper)<0 or self.delivered_work_upper>self.delivered_peak*self.duration: raise ValueError('invalid stage envelope')


def budget(pack,dry_mass,stages):
    """Conservative finite storage/peak/adiabatic lumped heat budget.
    All stage envelopes must be independently justified; no regenerative credit.
    Auxiliary energy fully thermalized; heat_upper covers other device losses.
    """
    dry_mass=rat(dry_mass); stages=tuple(stages)
    if not isinstance(pack,Pack) or dry_mass<=0 or not 1<=len(stages)<=64 or not all(isinstance(s,Stage) for s in stages): raise ValueError('invalid mission')
    energy=heat=peak=Q(0)
    for s in stages:
        aux=s.duration*s.auxiliary_power; delivered=s.delivered_work_upper+aux
        used=delivered/pack.efficiency; energy+=used
        heat+=used-delivered+aux+s.heat_upper
        peak=max(peak,(s.delivered_peak+s.auxiliary_power)/pack.efficiency)
    mass=dry_mass+pack.mass; checks=(energy<=pack.stored-pack.reserve,peak<=pack.peak,heat<=pack.heat_capacity*pack.thermal_margin)
    return dict(mass=mass,energy_upper=energy,remaining_lower=pack.stored-energy,peak_upper=peak,heat_upper=heat,temperature_rise_upper=heat/pack.heat_capacity,energy_ok=checks[0],peak_ok=checks[1],thermal_ok=checks[2],conditional_budget=all(checks),physical_success=False)


def activation_stage(layers,probe,distance,terms,coefficients,s0,s1,duration,auxiliary,bits=64):
    """Linear activation ramp at fixed geometry; conservative power/work bounds.
    Coefficients exact. No assumed physical actuator or heat recovery.
    """
    layers,terms,c=tuple(layers),tuple(terms),tuple(map(rat,coefficients)); s0,s1,t=map(rat,(s0,s1,duration))
    if len(terms)!=len(c) or len(terms)>2 or len(set(terms))!=len(terms) or not 0<=s0<=1 or not 0<=s1<=1 or t<=0: raise ValueError('invalid activation ramp')
    peak=Q(0)
    for (l,p),a in zip(terms,c):
        if type(p)!=int or p not in (1,2): raise ValueError('invalid term')
        D=kernel(layers,probe,distance,l,bits)['unit_potential']
        peak+=abs(a)*max(map(abs,D))*p*max(s0,s1)**(p-1)*abs(s1-s0)/t
    # Round generated power outward before crossing the public input boundary.
    peak=Q((peak*2**48).__ceil__(),2**48)
    # Count absolute possible work as heat too, allowing unrecovered braking or dissipation.
    return Stage(t,peak*t,peak,auxiliary,peak*t)


def force_range(layers,probe,distances,activations,terms,coefficients,bits=64):
    """Outward radial force enclosure over exterior distance/activation boxes."""
    layers,terms,c=tuple(layers),tuple(terms),tuple(map(rat,coefficients)); lo,hi=box(distances); s,t=box(activations)
    if len(terms)!=len(c) or len(terms)>2 or len(set(terms))!=len(terms) or not 0<=s<=t<=1: raise ValueError('invalid model')
    # Every attractive radial kernel increases toward zero with distance.
    a=exterior(layers,probe,lo,lo,bits); b=exterior(layers,probe,hi,lo,bits)
    f=(a['newton'][0],b['newton'][1])
    for (l,p),v in zip(terms,c):
        if type(p)!=int or p not in (1,2): raise ValueError('invalid term')
        a=kernel(layers,probe,lo,l,bits); b=kernel(layers,probe,hi,l,bits)
        f=add(f,scale(mul((a['unit_force'][0],b['unit_force'][1]),(s**p,t**p)),v))
    return f


def radial_mission(layers,pack,dry_mass,terms,c,start,finish,activation,t_ramp,t_move,t_hold,auxiliary,control_limit,bits=64):
    """Budget for declared radial rest-to-rest cubic ascent/hold/return.
    Required control force is NOT supplied by this model. Auxiliary power must
    cover all holding, electronics and unmodeled actuator loads; no regeneration.
    """
    if not isinstance(pack,Pack): raise ValueError('pack required')
    dry_mass,start,finish,s,tr,tm,th,aux,limit=map(rat,(dry_mass,start,finish,activation,t_ramp,t_move,t_hold,auxiliary,control_limit))
    if dry_mass<=0 or not 0<start<finish or not 0<=s<=1 or min(tr,tm,th)<=0 or min(aux,limit)<0: raise ValueError('invalid mission profile')
    layers,terms,c=tuple(layers),tuple(terms),tuple(c); mass=dry_mass+pack.mass
    ramp=activation_stage(layers,mass,start,terms,c,0,s,tr,aux,bits)
    f=force_range(layers,mass,(start,finish),(s,s),terms,c,bits)
    hold=force_range(layers,mass,(finish,finish),(s,s),terms,c,bits)
    stationary=force_range(layers,mass,(start,start),(0,s),terms,c,bits)
    delta=finish-start; speed=Q(3,2)*delta/tm; accel=6*delta/tm**2
    moving_control=mass*accel+max(map(abs,f)); control=max(moving_control,max(map(abs,hold)),max(map(abs,stationary)))
    peak=Q((moving_control*speed*2**48).__ceil__(),2**48)
    movement=Stage(tm,peak*tm,peak,aux,peak*tm)
    stages=(ramp,movement,Stage(th,0,0,aux,0),movement,ramp)
    result=budget(pack,dry_mass,stages)
    return dict(result,stages=stages,hold_force=hold,control_force_upper=control,control_limit_ok=control<=limit,conditional_profile_budget=result['conditional_budget'] and control<=limit,physical_success=False)


def validated_mission(layers,pack,dry_mass,train,holdout,lengths,bound,terms,c,profile,bits=64):
    """Check evidence against exact chosen coefficients, then budget same model.
    The external control authority and empirical provenance remain unverified.
    """
    if not isinstance(pack,Pack): raise ValueError('pack required')
    layers,train,holdout,lengths,terms,c=tuple(layers),tuple(train),tuple(holdout),tuple(map(rat,lengths)),tuple(terms),tuple(map(rat,c))
    mass=rat(dry_mass)+pack.mass; bound=rat(bound)
    options=discover(layers,mass,train,holdout,lengths,bound,bits)
    if len(terms)!=len(c) or any(abs(v)>bound for v in c) or not any(x['terms']==terms and x['robust'] for x in options):
        return dict(evidence_ok=False,conditional_profile_budget=False,physical_success=False)
    for d in train+holdout:
        l,h=force_range(layers,mass,(d.distance,d.distance),(d.activation,d.activation),terms,c,bits)
        if not d.measured[0]<=l<=h<=d.measured[1]: return dict(evidence_ok=False,conditional_profile_budget=False,physical_success=False)
    result=radial_mission(layers,pack,dry_mass,terms,c,*profile,bits=bits)
    return dict(result,evidence_ok=True)
