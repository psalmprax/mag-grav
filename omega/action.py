"""Bounded variational law discovery in normalized radial/activation coordinates.
Synthetic controls only; no inferred gravity coupling or flight certification.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
import json
import sympy as sp

R, S = sp.symbols('r s', real=True)
LIBRARY = tuple((n,m) for n in range(-3,3) for m in range(3) if (n,m)!=(0,0))


def rat(x):
    if type(x) not in (int,Q):
        raise ValueError('exact rational required')
    x=Q(x)
    if max(x.numerator.bit_length(),x.denominator.bit_length())>128:
        raise ValueError('rational input too large')
    return x


@dataclass(frozen=True)
class Sample:
    lab: str
    run: str
    r: Q
    s: Q
    fr: Q
    fs: Q

    def __post_init__(self):
        if not all(isinstance(v,str) and v.strip() for v in (self.lab,self.run)):
            raise ValueError('provenance required')
        for k in ('r','s','fr','fs'):
            object.__setattr__(self,k,rat(getattr(self,k)))
        if self.r<=0 or not 0<=self.s<=1:
            raise ValueError('outside declared domain')


def samples(rows):
    a=tuple(rows)
    if not 1<=len(a)<=32 or not all(isinstance(d,Sample) for d in a) or len({(d.lab,d.run) for d in a})!=len(a):
        raise ValueError('bounded unique samples required')
    return a


def gradient(term,r,s):
    n,m=term
    return (-n*r**(n-1)*s**m if n else Q(0),-m*r**n*s**(m-1) if m else Q(0))


def fit(A,b):
    """Exact elimination with full column rank and all residuals checked."""
    k=len(A[0]); a=[list(row)+[v] for row,v in zip(A,b)]
    for j in range(k):
        p=next((i for i in range(j,len(a)) if a[i][j]),None)
        if p is None: return None
        a[j],a[p]=a[p],a[j]; d=a[j][j]; a[j]=[x/d for x in a[j]]
        for i in range(len(a)):
            if i!=j and a[i][j]:
                d=a[i][j]; a[i]=[x-d*y for x,y in zip(a[i],a[j])]
    if any(row[-1] for row in a[k:]): return None
    return tuple(row[-1] for row in a[:k])


def fingerprint(a):
    return sha256(json.dumps([[d.lab,d.run,*map(str,(d.r,d.s,d.fr,d.fs))] for d in a],separators=(',',':')).encode()).hexdigest()


def propose(train,max_terms=3):
    """Generate Laurent-polynomial potentials, with fixed Newtonian baseline -1/r.
    Fit both conjugate forces jointly; no held-out observations supplied.
    """
    a=samples(train)
    if len({(d.r,d.s) for d in a})<3 or type(max_terms) is not int or not 1<=max_terms<=3:
        raise ValueError('three training conditions and 1..3 terms required')
    features={t:tuple(v for d in a for v in gradient(t,d.r,d.s)) for t in LIBRARY}
    target=tuple(v for d in a for v in (d.fr+1/d.r**2,d.fs))
    result=[()] if not any(target) else []; tested=1
    for k in range(1,max_terms+1):
        for terms in combinations(LIBRARY,k):
            tested+=1
            c=fit(list(zip(*(features[t] for t in terms))),target)
            if c is not None and all(c):
                result.append(tuple(zip(terms,c)))
    return {'version':1,'training_digest':fingerprint(a),'max_terms':max_terms,'tested':tested,'candidates':tuple(result)}


def potential(candidate):
    if not isinstance(candidate,tuple) or not 0<=len(candidate)<=3:
        raise ValueError('invalid support')
    terms=[t for t,c in candidate]
    if len(set(terms))!=len(terms) or any(t not in LIBRARY for t in terms) or any(not rat(c) for t,c in candidate):
        raise ValueError('invalid terms')
    return -1/R+sum(sp.Rational(rat(c))*R**n*S**m for (n,m),c in candidate)


def certify(candidate,train,holdout):
    """Independent SymPy differentiation and substitution; not a new physics proof."""
    a,b=samples(train),samples(holdout)
    if {d.lab for d in a}&{d.lab for d in b} or {(d.r,d.s) for d in a}&{(d.r,d.s) for d in b}:
        raise ValueError('disjoint labs and conditions required')
    u=potential(candidate); forces=tuple(-sp.diff(u,x) for x in (R,S))
    def checks(rows):
        return all(tuple(Q(f.subs({R:sp.Rational(d.r),S:sp.Rational(d.s)})) for f in forces)==(d.fr,d.fs) for d in rows)
    return {'training':checks(a),'holdout':checks(b),'mixed_derivatives':sp.simplify(sp.diff(forces[0],S)-sp.diff(forces[1],R))==0,'physical_success':False}


def replay(train,holdout,proposal):
    if proposal!=propose(train,proposal['max_terms']):
        raise ValueError('proposal does not replay')
    return tuple((c,certify(c,train,holdout)) for c in proposal['candidates'])


def equilibrium(candidate,r,s):
    """Exact local Hessian test for two normalized coordinates, not 3D hover."""
    r,s=rat(r),rat(s)
    if r<=0 or not 0<s<1: raise ValueError('interior point required')
    u=potential(candidate); sub={R:sp.Rational(r),S:sp.Rational(s)}
    g=tuple(Q(sp.diff(u,x).subs(sub)) for x in (R,S))
    h=sp.hessian(u,(R,S)).subs(sub); a,b,c=map(Q,(h[0,0],h[0,1],h[1,1])); det=a*c-b*b
    return {'gradient':g,'hessian':((a,b),(b,c)),'determinant':det,'relaxed_radial_stiffness':a-b*b/c if c>0 else None,'strict_local_minimum':g==(0,0) and a>0 and det>0,'physical_success':False}


def action(candidate):
    """Dimensionally explicit two-body Lagrangian in SI; scales positive.
    z1,z2,L are lengths, v1,v2 velocities, s dimensionless, w=ds/dt.
    E energy, m1,m2 masses, J activation inertia in joule second squared.
    """
    z1,z2,v1,v2,w=sp.symbols('z1 z2 v1 v2 w',real=True)
    L,E,m1,m2,J=sp.symbols('L E m1 m2 J',positive=True)
    U=E*potential(candidate).subs(R,(z2-z1)/L)
    T=(m1*v1**2+m2*v2**2+J*w**2)/2
    f1,f2,fs=tuple(-sp.diff(U,x) for x in (z1,z2,S))
    return {'lagrangian':T-U,'energy':T+U,'forces':(f1,f2,fs),'translation_residual':sp.simplify(f1+f2)}


def measurement_plan(candidates, grid, error):
    """Rank conditions by worst pairwise L-infinity force separation.
    Disjoint error boxes require separation > twice the declared error.
    Synthetic design only, no verified measurement noise or apparatus limits.
    """
    candidates,grid=tuple(candidates),tuple(grid); error=rat(error)
    if not 2<=len(candidates)<=16 or not 1<=len(grid)<=64 or error<0:
        raise ValueError('bounded candidate and condition sets required')
    u=[potential(c) for c in candidates]
    f=[tuple(-sp.diff(v,x) for x in (R,S)) for v in u]
    result=[]
    for r,s in grid:
        r,s=rat(r),rat(s)
        if r<=0 or not 0<=s<=1: raise ValueError('invalid condition')
        sub={R:sp.Rational(r),S:sp.Rational(s)}
        pred=[tuple(Q(v.subs(sub)) for v in fs) for fs in f]
        separation=min(max(abs(x-y) for x,y in zip(a,b)) for a,b in combinations(pred,2))
        result.append((r,s,separation,separation>2*error))
    return tuple(sorted(result,key=lambda d:(-d[2],d[0],d[1])))
