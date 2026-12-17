"""Exact bounded variational screening and restricted two-field actions."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
import sympy as sp
from omega.action import R, S, LIBRARY, rat, gradient, fit, potential


@dataclass(frozen=True)
class BoxSample:
    lab: str
    run: str
    r: Q
    s: Q
    radial: tuple
    activation: tuple

    def __post_init__(self):
        if not all(isinstance(x,str) and x.strip() for x in (self.lab,self.run)):
            raise ValueError('provenance required')
        for k in ('r','s'):
            object.__setattr__(self,k,rat(getattr(self,k)))
        if self.r<=0 or not 0<=self.s<=1: raise ValueError('invalid coordinates')
        for k in ('radial','activation'):
            a=tuple(map(rat,getattr(self,k)))
            if len(a)!=2 or a[0]>a[1]: raise ValueError('invalid interval')
            object.__setattr__(self,k,a)


def dot(a,b): return sum(x*y for x,y in zip(a,b))


def vertices(rows,k):
    out=set()
    for subset in combinations(rows,k):
        x=fit([a for a,_ in subset],[b for _,b in subset])
        if x is not None and all(dot(a,x)<=b for a,b in rows): out.add(x)
    return tuple(sorted(out))


def uncertain(train,holdout,library=((-2,1),(0,1),(0,2)),bound=10,max_terms=3):
    """Exact coefficient polytopes, training fixed before holdout. Includes null."""
    a,b,library=tuple(train),tuple(holdout),tuple(library); bound=rat(bound)
    if not a or not b or len(a)+len(b)>8 or not all(isinstance(d,BoxSample) for d in a+b): raise ValueError('bounded data required')
    if not 1<=len(library)<=4 or len(set(library))!=len(library) or any(t not in LIBRARY for t in library) or type(max_terms) is not int or not 1<=max_terms<=min(3,len(library)) or bound<=0: raise ValueError('invalid library or bound')
    if {d.lab for d in a}&{d.lab for d in b} or {(d.r,d.s) for d in a}&{(d.r,d.s) for d in b} or len({(d.lab,d.run) for d in a+b})!=len(a+b): raise ValueError('distinct labs, conditions and runs required')
    def baseline(d): return (-1/d.r**2,Q(0))
    def rows(data,terms):
        out=[]
        for d in data:
            for i,(lo,hi) in enumerate((d.radial,d.activation)):
                v=tuple(gradient(t,d.r,d.s)[i] for t in terms); f=baseline(d)[i]
                out.extend(((v,hi-f),(tuple(-x for x in v),f-lo)))
        return out
    null=lambda d: d.radial[0]<=baseline(d)[0]<=d.radial[1] and d.activation[0]<=0<=d.activation[1]
    ok=all(map(null,a)); val=ok and all(map(null,b))
    out=[dict(terms=(),training_feasible=ok,compatible=val,robust=val,predictions=tuple(tuple((v,v) for v in baseline(d)) for d in b) if ok else (),physical_success=False)]
    for k in range(1,max_terms+1):
        for terms in combinations(library,k):
            box=[(tuple(Q(sign if i==j else 0) for i in range(k)),bound) for j in range(k) for sign in (-1,1)]
            tr=box+rows(a,terms); vs=vertices(tr,k); pred=[]
            for d in b:
                if vs:
                    pairs=[]
                    for i,f in enumerate(baseline(d)):
                        v=tuple(gradient(t,d.r,d.s)[i] for t in terms)
                        vals=[f+dot(v,x) for x in vs]; pairs.append((min(vals),max(vals)))
                    pred.append(tuple(pairs))
            robust=bool(vs and all(lo<=l<=h<=hi for d,p in zip(b,pred) for (lo,hi),(l,h) in zip((d.radial,d.activation),p)))
            compatible=bool(vs and (robust or vertices(tr+rows(b,terms),k)))
            out.append(dict(terms=terms,training_feasible=bool(vs),compatible=compatible,robust=robust,predictions=tuple(pred),training_vertices=vs,physical_success=False))
    return tuple(out)


def interval_sum(terms,r,s):
    """Exact natural interval evaluation of a Laurent polynomial on r>0,s>=0."""
    lo=hi=Q(0)
    for coeff,n,m in terms:
        a,b=sorted((r[0]**n,r[1]**n)); c,d=sorted((s[0]**m,s[1]**m))
        x,y=sorted((coeff*a*c,coeff*b*d)); lo+=x; hi+=y
    return lo,hi


def neighborhood(candidate,r,s):
    r,s=tuple(map(rat,r)),tuple(map(rat,s))
    if len(r)!=2 or len(s)!=2 or not 0<r[0]<r[1] or not 0<=s[0]<s[1]<=1: raise ValueError('invalid box')
    u=sp.expand(potential(candidate))
    def bound(f):
        terms=[]
        for t in sp.Add.make_args(sp.expand(f)):
            if t==0: continue
            p=t.as_powers_dict(); n,m=int(p.get(R,0)),int(p.get(S,0))
            terms.append((Q(t/(R**n*S**m)),n,m))
        return interval_sum(terms,r,s)
    a,b,c=(bound(sp.diff(u,x,y)) for x,y in ((R,R),(R,S),(S,S)))
    cross=max(map(abs,b)); det=a[0]*c[0]-cross**2 if min(a[0],c[0])>0 else None
    return dict(hessian=(a,b,c),determinant_lower=det,uniform_positive=det is not None and det>0,physical_success=False)


def field_actions():
    """Generate bounded Lorentz-scalar two-real-field actions in flat spacetime.
    Dimensionless natural-unit normalization; canonical kinetic matrix fixed.
    Even powers per field, degree 2 or 4, nonnegative coefficients only.
    """
    p,q=sp.symbols('phi chi',real=True)
    terms=(p*p,q*q,p**4,p*p*q*q,q**4)
    return tuple(tuple(i for i in support) for k in (1,2,3) for support in combinations(range(len(terms)),k))


def field_model(support,coefficients):
    if support not in field_actions(): raise ValueError('unknown support')
    c=tuple(map(rat,coefficients))
    if len(c)!=len(support) or min(c)<=0: raise ValueError('positive coefficients required')
    p,q=sp.symbols('phi chi',real=True); terms=(p*p,q*q,p**4,p*p*q*q,q**4)
    V=sum(sp.Rational(x)*terms[i] for i,x in zip(support,c))
    K=sp.eye(2); forces=tuple(-sp.diff(V,x) for x in (p,q))
    return dict(potential=V,box_sources=forces,kinetic=K,principal_speed=Q(1),potential_nonnegative=True,physical_success=False)


def discover_fields(train,holdout):
    """Recover canonical two-field source terms from exact normalized observations.
    Rows (lab,run,phi,chi,box_phi,box_chi); flat spacetime, not measured data.
    """
    def parse(data):
        a=[]
        for lab,run,p,q,f,g in data:
            if not all(isinstance(x,str) and x.strip() for x in (lab,run)): raise ValueError('provenance required')
            a.append((lab,run,*map(rat,(p,q,f,g))))
        if not 1<=len(a)<=16 or len({d[:2] for d in a})!=len(a): raise ValueError('bounded unique data required')
        return a
    a,b=parse(train),parse(holdout)
    if {d[0] for d in a}&{d[0] for d in b} or {d[2:4] for d in a}&{d[2:4] for d in b}: raise ValueError('disjoint labs and conditions required')
    p,q=sp.symbols('phi chi',real=True)
    def features(x,y): return ((-2*x,0,-4*x**3,-2*x*y*y,0),(0,-2*y,0,-2*x*x*y,-4*y**3))
    result=[]
    for support in field_actions():
        A=[[Q(v[i]) for i in support] for d in a for v in features(*d[2:4])]
        c=fit(A,[v for d in a for v in d[4:]])
        if c is None or min(c)<=0: continue
        m=field_model(support,c)
        verified=all(tuple(Q(v.subs({p:sp.Rational(x),q:sp.Rational(y)})) for v in m['box_sources'])==(f,g) for _,_,x,y,f,g in b)
        result.append(dict(support=support,coefficients=c,holdout=verified,physical_success=False))
    return tuple(result)
