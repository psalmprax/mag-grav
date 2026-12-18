"""Continuous support bounds and range/energy screening for a prescribed Yukawa model."""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

G=Q(66743,10**15)


def rat(x):
    if type(x) not in (int,Q): raise ValueError('rational input required')
    x=Q(x)
    if max(x.numerator.bit_length(),x.denominator.bit_length())>128: raise ValueError('input too large')
    return x


def box(x):
    x=tuple(map(rat,x))
    if len(x)!=2 or x[0]>x[1]: raise ValueError('ordered bounds required')
    return x


def add(a,b): return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b]; return min(v),max(v)


def exp_bound(x,bits):
    if x>=bits: return Q(0),Q(1,2**bits)
    k=0
    while x>1: x/=2; k+=1
    t=s=Q(1); j=0; n=2**(bits+12)
    while True:
        j+=1; t*=x/j; old=s; s+=(-1)**j*t
        if t<=Q(1,n): break
    l,h=Q((min(old,s)*n).__floor__(),n),Q((max(old,s)*n).__ceil__(),n)
    for _ in range(k): l,h=Q((l*l*n).__floor__(),n),Q((h*h*n).__ceil__(),n)
    return max(Q(0),l),min(Q(1),h)


def root(x,bits):
    n=2**bits; k=isqrt((x*n*n).__floor__()); l=Q(k,n)
    return l,l if l*l==x else Q(k+1,n)


@dataclass(frozen=True)
class Cell:
    mass: Q
    axes: tuple
    def __post_init__(self):
        object.__setattr__(self,'mass',rat(self.mass)); object.__setattr__(self,'axes',tuple(map(box,self.axes)))
        if self.mass<=0 or len(self.axes)!=3: raise ValueError('positive mass and 3D support required')


def response(a,b,length,activation,bits=64):
    """All positive distributions supported by each cell with its exact total mass.
    No uniform-density assumption. Fixed nominal G, static interaction only.
    """
    a,b=tuple(a),tuple(b); length=box(length); activation=rat(activation)
    if not 1<=len(a)<=64 or not 1<=len(b)<=64 or not all(isinstance(v,Cell) for v in a+b) or length[0]<=0 or not 0<=activation<=1 or type(bits)!=int or not 32<=bits<=96: raise ValueError('invalid support or parameters')
    f=[(Q(0),Q(0)) for _ in range(3)]; y=f.copy(); D=(Q(0),Q(0))
    for u in a:
        for v in b:
            ds=[(j[0]-i[1],j[1]-i[0]) for i,j in zip(u.axes,v.axes)]
            lo=root(sum((0 if l<=0<=h else min(l*l,h*h)) for l,h in ds),bits)[0]
            hi=root(sum(max(l*l,h*h) for l,h in ds),bits)[1]
            if lo<=0: raise ValueError('supports not provably separated')
            # r^-3(1+r/lambda)exp(-r/lambda) decreases in r, increases in lambda.
            el=exp_bound(hi/length[0],bits)[0]; eh=exp_bound(lo/length[1],bits)[1]; g=G*u.mass*v.mass
            N=(g/hi**3,g/lo**3); Y=(g*(1+hi/length[0])*el/hi**3,g*(1+lo/length[1])*eh/lo**3)
            for i,d in enumerate(ds):
                f[i]=add(f[i],mul(N,d)); y[i]=add(y[i],mul(mul(Y,d),(activation,activation)))
            D=add(D,(-g*eh/lo,-g*el/hi))
    return dict(newton=tuple(f),unit_alpha=tuple(y),activation_derivative=D,physical_success=False)


def clip(region,a,b):
    if region is None: return None
    l,h=region
    if a>0: h=min(h,b/a)
    elif a<0: l=max(l,b/a)
    elif b<0: return None
    return (l,h) if l<=h else None


@dataclass(frozen=True)
class Sample:
    lab: str
    condition: str
    a: tuple
    b: tuple
    activation: Q
    other: tuple
    observed: tuple
    def __post_init__(self):
        if not all(isinstance(v,str) and v.strip() for v in (self.lab,self.condition)): raise ValueError('provenance required')
        for k in ('a','b'): object.__setattr__(self,k,tuple(getattr(self,k)))
        for k in ('other','observed'): object.__setattr__(self,k,box(getattr(self,k)))
        object.__setattr__(self,'activation',rat(self.activation))


def observations(rows,length,bits):
    out=[]
    for d in rows:
        f=response(d.a,d.b,length,d.activation,bits)
        out.append((add(f['newton'][2],d.other),f['unit_alpha'][2],d.observed))
    return out


def constrain(region,rows,sign,robust):
    for (bl,bh),(rl,rh),(yl,yh) in rows:
        if sign<0: rl,rh=rh,rl
        if robust: region=clip(clip(region,-rl,bl-yl),rh,yh-bh)
        else: region=clip(clip(region,rl,yh-bl),-rh,bh-yl)
        if region is None: break
    return region


def range_search(train,holdout,length,bound,depth=4,bits=64):
    """Cover continuous range domain by dyadic subdivision, exclude only impossible boxes.
    Survivors may be spurious. Robust subset sufficient across whole range box.
    """
    a,b=tuple(train),tuple(holdout); length=box(length); bound=rat(bound)
    if not a or not b or len(a)+len(b)>16 or not all(isinstance(d,Sample) for d in a+b) or length[0]<=0 or bound<=0 or type(depth)!=int or not 0<=depth<=7: raise ValueError('bounded search required')
    if (2**(depth+1)-1)*sum(len(d.a)*len(d.b) for d in a+b)>50000: raise ValueError('range search pair budget exceeded')
    sig=lambda d:(frozenset((v.mass,v.axes,d.a.count(v)) for v in d.a),frozenset((v.mass,v.axes,d.b.count(v)) for v in d.b),d.activation,d.other)
    if {d.lab for d in a}&{d.lab for d in b} or len({d.condition for d in a+b})!=len(a+b) or {sig(d) for d in a}&{sig(d) for d in b}: raise ValueError('disjoint observations required')
    out=[]
    def visit(lam,k):
        regions=[]; tr_rows=observations(a,lam,bits); ho_rows=observations(b,lam,bits)
        for sign,domain in ((-1,(-bound,Q(0))),(1,(Q(0),bound))):
            tr=constrain(domain,tr_rows,sign,False); co=constrain(tr,ho_rows,sign,False)
            ro=constrain(constrain(co,tr_rows,sign,True),ho_rows,sign,True)
            regions.append((co,ro))
        if not any(co is not None for co,_ in regions) or k==0 or lam[0]==lam[1]:
            out.append((lam,tuple(regions))); return
        mid=sum(lam)/2; visit((lam[0],mid),k-1); visit((mid,lam[1]),k-1)
    visit(length,depth)
    return tuple(out)


def mission(sample,length,alpha,target,activation_start,stored,eff,power,duration,bits=64):
    """Robust force and budget at fixed geometry; no regeneration credit.
    Budget includes one activation transition and declared auxiliary power only.
    """
    if not isinstance(sample,Sample): raise ValueError('mission sample required')
    alpha=box(alpha); target,s0,E,eta,P,t=map(rat,(target,activation_start,stored,eff,power,duration))
    if target<=0 or not 0<=s0<=1 or E<0 or not 0<eta<=1 or P<0 or t<=0: raise ValueError('invalid budget')
    f=response(sample.a,sample.b,length,sample.activation,bits)
    force=add(add(f['newton'][2],sample.other),mul(alpha,f['unit_alpha'][2]))
    work=mul(mul(alpha,f['activation_derivative']),(sample.activation-s0,)*2)
    demand=(max(Q(0),work[1])+P*t)/eta
    return dict(force=force,activation_work=work,energy_upper=demand,force_certified=force[0]>=target,budget_certified=demand<=E,conditional_feasible=force[0]>=target and demand<=E,physical_success=False)



def certified_missions(train,holdout,sample,length,bound,target,activation_start,stored,eff,power,duration,depth=4,bits=64):
    """Recompute evidence regions; restrict robust subsets by force and energy.
    No robust subset means not certified, not necessarily impossible.
    """
    train,holdout=tuple(train),tuple(holdout)
    if not isinstance(sample,Sample) or sample.condition in {d.condition for d in train+holdout}: raise ValueError('new mission condition required')
    target,s0,E,eta,P,t=map(rat,(target,activation_start,stored,eff,power,duration))
    mission(sample,length,(0,0),target,s0,E,eta,P,t,bits)
    result=[]
    for lam,regions in range_search(train,holdout,length,bound,depth,bits):
        f=response(sample.a,sample.b,lam,sample.activation,bits); base=add(f['newton'][2],sample.other)[0]
        work=mul(f['activation_derivative'],(sample.activation-s0,)*2); energy=E*eta-P*t
        for sign,(compatible,robust) in zip((-1,1),regions):
            if robust is None or energy<0: continue
            slope=f['unit_alpha'][2][1 if sign<0 else 0]; cost=work[0 if sign<0 else 1]
            feasible=clip(clip(robust,-slope,base-target),cost,energy)
            if feasible is not None:
                # Computed rationals can exceed the public input bit budget;
                # retain exact internal regions rather than round them inward.
                result.append((lam,feasible))
    return dict(certified_regions=tuple(result),conditional_feasible=bool(result),physical_success=False)
