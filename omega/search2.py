"""Exact bounded two-coefficient force-law screening, no experimental claims."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations


def rational(x):
    if type(x) not in (int,Q): raise ValueError('rational input required')
    v=Q(x)
    if max(v.numerator.bit_length(),v.denominator.bit_length())>128: raise ValueError('input too large')
    return v


@dataclass(frozen=True)
class Observation:
    lab: str
    run: str
    distance: Q
    activation: Q
    lower: Q
    upper: Q

    def __post_init__(self):
        if not isinstance(self.lab,str) or not isinstance(self.run,str) or not self.lab.strip() or not self.run.strip(): raise ValueError('provenance required')
        for k in ('distance','activation','lower','upper'): object.__setattr__(self,k,rational(getattr(self,k)))
        if self.distance<=0 or not 0<=self.activation<=1 or self.lower>self.upper: raise ValueError('invalid observation')


def vertices(rows):
    """Feasible vertices of a nonempty bounded planar half-space intersection."""
    out=set()
    for (a,b,c),(d,e,f) in combinations(rows,2):
        det=a*e-b*d
        if not det: continue
        x=(c*e-b*f)/det; y=(a*f-c*d)/det
        if all(u*x+v*y<=w for u,v,w in rows): out.add((x,y))
    return tuple(sorted(out))


def screen(train,holdout,n,bound):
    """F=(a+b*s)/r**n, coefficient box [-bound,bound]^2.
    Exact compatibility and robust prediction containment, no holdout refit.
    """
    train,holdout=tuple(train),tuple(holdout); bound=rational(bound)
    data=train+holdout
    if not train or not holdout or len(data)>32 or bound<=0 or type(n) is not int or not 1<=n<=16 or not all(isinstance(d,Observation) for d in data): raise ValueError('bounded search domain required')
    if {d.lab for d in train}&{d.lab for d in holdout} or len({(d.lab,d.run) for d in data})!=len(data): raise ValueError('declared lab-disjoint unique runs required')
    if len({d.activation for d in train})<2 or not ({(d.distance,d.activation) for d in holdout}-{(d.distance,d.activation) for d in train}): raise ValueError('activation diversity and new holdout condition required')
    def constraints(obs):
        return [(a,b,c) for d in obs for a,b,c in ((Q(1),d.activation,d.upper*d.distance**n),(-Q(1),-d.activation,-d.lower*d.distance**n))]
    box=[(Q(1),Q(0),bound),(-Q(1),Q(0),bound),(Q(0),Q(1),bound),(Q(0),-Q(1),bound)]
    rows=box+constraints(train); v=vertices(rows); predictions=[]
    for d in holdout:
        f=[(a+b*d.activation)/d.distance**n for a,b in v]
        if f: predictions.append((min(f),max(f)))
    return {'training_vertices':v,'predictions':tuple(predictions),'compatible':bool(v and vertices(rows+constraints(holdout))),
            'robust':bool(v and all(d.lower<=lo<=hi<=d.upper for d,(lo,hi) in zip(holdout,predictions))), 'physical_success':False}
