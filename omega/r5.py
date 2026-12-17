"""Finite loop interactions, transactional onboard energy and exact interval search."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import isfinite, pi
import numpy as np
from omega.r4 import Reservoir, rat, solve_exact, row, MU0


@dataclass(frozen=True)
class Loop:
    center: tuple
    normal: tuple
    radius: float
    current: float

    def mesh(self, n):
        c=np.asarray(self.center,float); u=np.asarray(self.normal,float)
        if c.shape!=(3,) or u.shape!=(3,) or not np.isfinite([*c,*u,self.radius,self.current]).all() or self.radius<=0 or np.linalg.norm(u)==0:
            raise ValueError('invalid loop')
        u=u/np.linalg.norm(u); e=np.eye(3)[np.argmin(abs(u))]; e=np.cross(u,e); e/=np.linalg.norm(e); f=np.cross(u,e)
        t=np.arange(n)*2*pi/n
        p=self.radius*(np.cos(t)[:,None]*e+np.sin(t)[:,None]*f)
        dl=self.radius*2*pi/n*(-np.sin(t)[:,None]*e+np.cos(t)[:,None]*f)
        return c+p,dl,p


def interaction(a,b,n=128):
    """Two static circular filaments. Independent Lorentz sums; no self-force."""
    if not isinstance(a,Loop) or not isinstance(b,Loop) or type(n) is not int or not 32<=n<=512: raise ValueError('bounded loop pair required')
    x,dx,rx=a.mesh(n); y,dy,ry=b.mesh(n)
    d=x[:,None,:]-y[None,:,:]; r=np.linalg.norm(d,axis=2)
    if r.min()<8*max(a.radius,b.radius)/n: raise ValueError('near or intersecting filaments')
    k=MU0/(4*pi); inv=r**-3
    ba=k*b.current*np.sum(np.cross(dy[None,:,:],d)*inv[:,:,None],axis=1)
    bb=k*a.current*np.sum(np.cross(dx[:,None,:],-d)*inv[:,:,None],axis=0)
    fa=a.current*np.cross(dx,ba); fb=b.current*np.cross(dy,bb)
    F=fa.sum(axis=0); H=fb.sum(axis=0); T=np.cross(rx,fa).sum(axis=0); U=np.cross(ry,fb).sum(axis=0)
    m=k*np.sum((dx@dy.T)/r)
    tr=T+U+np.cross(np.asarray(a.center)-np.asarray(b.center),F)
    return dict(mutual_H=float(m),force_a=F,force_b=H,torque_a=T,torque_b=U,force_residual=F+H,torque_residual=tr)


def onboard_step(model,state,reservoir,dt,voltage):
    """Immutable step: reject unaffordable terminal work; conversion heat exported.
    Uses net midpoint terminal work, not substep peak power or battery chemistry.
    """
    if not isinstance(reservoir,Reservoir): raise ValueError('reservoir required')
    new,ledger=model.step(state,dt,voltage)
    battery,heat=reservoir.exchange(ledger['drive_J'])
    residual=ledger['total_residual_J']+battery.remaining-reservoir.remaining+ledger['drive_J']+heat
    if not isfinite(residual) or abs(residual)>1e-8*max(1.,reservoir.capacity,abs(ledger['drive_J'])): raise ArithmeticError('onboard energy residual')
    return new,battery,dict(ledger,conversion_heat_J=heat,onboard_residual_J=residual)


def interval_search(train,holdout,library=((-2,0),(-2,1),(0,2)),bound=10,max_terms=3):
    """Exact bounded polytopes for normalized force; at most 3 coefficients.
    Record: (lab,run,distance,activation,lower,upper), rational only.
    """
    train,holdout,library=tuple(train),tuple(holdout),tuple(library); bound=rat(bound)
    if not train or not holdout or len(train)+len(holdout)>12 or not 1<=len(library)<=5 or type(max_terms) is not int or not 1<=max_terms<=min(3,len(library)) or bound<=0: raise ValueError('bounded search required')
    if any(type(t) is not tuple or len(t)!=2 or any(type(v) is not int for v in t) or not -8<=t[0]<=8 or not 0<=t[1]<=4 for t in library) or len(set(library))!=len(library): raise ValueError('invalid library')
    def parse(data):
        out=[]
        for lab,run,r,s,lo,hi in data:
            if not isinstance(lab,str) or not isinstance(run,str) or not lab.strip() or not run.strip(): raise ValueError('provenance required')
            r,s,lo,hi=map(rat,(r,s,lo,hi))
            if r<=0 or not 0<=s<=1 or lo>hi: raise ValueError('invalid interval')
            out.append((lab,run,r,s,lo,hi))
        return out
    a,b=parse(train),parse(holdout)
    if {d[0] for d in a}&{d[0] for d in b} or len({d[:2] for d in a+b})!=len(a+b) or {d[2:4] for d in a}&{d[2:4] for d in b}: raise ValueError('disjoint labs and conditions required')
    def dot(x,y): return sum(u*v for u,v in zip(x,y))
    def vertices(rows,k):
        out=set()
        for chosen in combinations(rows,k):
            x=solve_exact([v for v,_ in chosen],[c for _,c in chosen])
            if x is not None and all(dot(v,x)<=c for v,c in rows): out.add(x)
        return tuple(sorted(out))
    results=[]
    for k in range(1,max_terms+1):
        for terms in combinations(library,k):
            box=[(tuple(Q(sign if i==j else 0) for i in range(k)),bound) for j in range(k) for sign in (-1,1)]
            def constraints(data):
                out=[]
                for _,_,r,s,lo,hi in data:
                    v=tuple(row(r,s,terms)); out.extend(((v,hi),(tuple(-x for x in v),-lo)))
                return out
            rows=box+constraints(a); vs=vertices(rows,k)
            pred=[]
            for _,_,r,s,lo,hi in b:
                vals=[dot(v,row(r,s,terms)) for v in vs]
                if vals: pred.append((min(vals),max(vals)))
            compatible=bool(vs and vertices(rows+constraints(b),k))
            robust=bool(vs and all(d[-2]<=lo<=hi<=d[-1] for d,(lo,hi) in zip(b,pred)))
            results.append(dict(terms=terms,training_vertices=vs,predictions=tuple(pred),compatible=compatible,robust=robust,physical_success=False))
    return tuple(results)
