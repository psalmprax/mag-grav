"""Directed fixed-point interval Taylor integration of the R32 diamond.

Point or narrow interval parameters, exactly split pulse boundaries. The
validated tube encloses every intermediate state, not just mesh endpoints.
The result is a model enclosure, with no validation of actual materials.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

S=10**36
ZERO=(0,0)
ONE=(S,S)

def interval(a,b=None):
    a=Q(a); b=a if b is None else Q(b)
    if a>b: raise ValueError('reversed interval')
    return (a*S)//1,-((-b*S)//1)

def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]
def mul(a,b):
    v=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(v)//S,-((-max(v))//S)
def div(a,n): return a[0]//n,-((-a[1])//n)
def hull(a,b): return min(a[0],b[0]),max(a[1],b[1])
def sum_i(seq):
    l=h=0
    for a,b in seq:l+=a;h+=b
    return l,h
def square(a):
    x,y=a
    lo=0 if x<=0<=y else min(x*x,y*y)
    return lo//S,-((-max(x*x,y*y))//S)

def sqrt_q(x):
    v=Q(x)*S*S
    a=isqrt(v.numerator//v.denominator)
    return a,a+(a*a!=v)

def arctan(x):
    x=Q(x); term=x; total=Q(0)
    for k in range(60):
        total+=term/(2*k+1)
        term*=-x*x
    return total,total+term/121

def pi_interval():
    a,b=arctan(Q(1,5)); c,d=arctan(Q(1,239))
    return interval(16*a-4*d,16*b-4*c)

class Graph:
    def __init__(self,n):
        self.n=n; self.nodes=[('input',i) for i in range(n)]
    def const(self,v):
        self.nodes.append(('const',v));return len(self.nodes)-1
    def _is_zero(self,idx):
        return self.nodes[idx]==('const',ZERO)
    def op(self,k,a,b):
        self.nodes.append((k,a,b));return len(self.nodes)-1
    def a(self,a,b):
        if self._is_zero(a): return b
        if self._is_zero(b): return a
        return self.op('add',a,b)
    def m(self,a,b):
        if self._is_zero(a): return a
        if self._is_zero(b): return b
        return self.op('mul',a,b)
    def sqr(self,a):
        if self._is_zero(a): return a
        self.nodes.append(('sqr',a));return len(self.nodes)-1
    def scale(self,a,v):
        if v==ZERO or self._is_zero(a): return self.const(ZERO)
        if v==ONE: return a
        if v==(-S,-S): return self.minus(a)
        self.nodes.append(('cscale',a,v));return len(self.nodes)-1
    def minus(self,a):
        if self._is_zero(a): return a
        self.nodes.append(('neg',a));return len(self.nodes)-1
    def sub(self,a,b):return self.a(a,self.minus(b))
    def conj(self,a):return a[0],self.minus(a[1])
    def cmul(self,a,b):
        return self.sub(self.m(a[0],b[0]),self.m(a[1],b[1])),self.a(self.m(a[0],b[1]),self.m(a[1],b[0]))
    def cscale(self,a,b):return self.m(a[0],b),self.m(a[1],b)
    def ca(self,a,b):return self.a(a[0],b[0]),self.a(a[1],b[1])
    def norm(self,a):return self.a(self.sqr(a[0]),self.sqr(a[1]))
    def linear(self,values):
        out=values[0]
        for x in values[1:]:out=self.a(out,x)
        return out
    def eval(self,y,degree):
        coef=[[v] for v in y]+[[] for _ in self.nodes[self.n:]]
        for k in range(degree):
            for i,node in enumerate(self.nodes[self.n:],self.n):
                tag=node[0]
                if tag=='const':v=node[1] if k==0 else ZERO
                elif tag=='add':v=add(coef[node[1]][k],coef[node[2]][k])
                elif tag=='neg':v=neg(coef[node[1]][k])
                elif tag=='cscale':v=mul(coef[node[1]][k],node[2])
                elif tag=='sqr':
                    a=coef[node[1]]
                    if k==0:
                        v=square(a[0])
                    else:
                        half=(k+1)//2
                        s=sum_i(mul(a[j],a[k-j]) for j in range(half))
                        v=(2*s[0],2*s[1])
                        if k%2==0:
                            v=add(v,square(a[half]))
                else:
                    a,b=coef[node[1]],coef[node[2]]
                    v=sum_i(mul(a[j],b[k-j]) for j in range(k+1))
                coef[i].append(v)
            for i,j in enumerate(self.output):
                coef[i].append(div(coef[j][k],k+1))
        return coef[:self.n]

@lru_cache(maxsize=32)
def graph(T, rate, phase, first, second):
    g=Graph(16)
    a,b,c,u,v=[(i,i+1) for i in range(0,10,2)]
    # state 10 signed work, 11 integrated weighted bare loss, then pulse oscillators
    z=g.const(ZERO); one=g.const(ONE)
    omega=mul(pi_interval(),interval(Q(2,T)))
    amp=interval(Q(14,100))
    amp2=mul(amp,sqrt_q(Q(1,2)))
    p=g.scale(g.sub(one,12),amp) if first else z
    dp=g.scale(13,mul(amp,omega)) if first else z
    q=g.scale(g.sub(one,14),amp2) if second else z
    dq=g.scale(15,mul(amp2,omega)) if second else z
    e=tuple(g.const(x if isinstance(x,tuple) else interval(x)) for x in phase)
    ec=g.conj(e)
    mix=g.ca(b,g.cmul(ec,c))
    interactions=[g.cscale(g.cmul(b,c),p),
      g.ca(g.cscale(g.cmul(a,g.conj(c)),p),g.cscale(g.cmul(u,v),q)),
      g.ca(g.cscale(g.cmul(a,g.conj(b)),p),g.cscale(g.cmul(e,g.cmul(u,v)),q)),
      g.cscale(g.cmul(mix,g.conj(v)),q),g.cscale(g.cmul(mix,g.conj(u)),q)]
    gamma=[mul(interval(Q(x,1000)),rate) for x in (4,12,20,8,8)]
    rhs=[]
    for i,(real,imag) in enumerate(interactions):
        damping=div(neg(gamma[i]),2)
        rhs.extend([g.a(imag,g.scale(2*i,damping)),
                    g.a(g.minus(real),g.scale(2*i+1,damping))])
    work=g.scale(g.a(g.m(dp,g.cmul(g.conj(a),g.cmul(b,c))[0]),
                     g.m(dq,g.cmul(g.conj(mix),g.cmul(u,v))[0])),interval(2))
    loss=g.linear([g.scale(g.norm(s),mul(gamma[i],interval(f)))
                   for i,(s,f) in enumerate(zip((a,b,c,u,v),(4,2,2,1,1)))])
    rhs.extend([work,loss,
                g.scale(13,neg(omega)) if first else z,g.scale(12,omega) if first else z,
                g.scale(15,neg(omega)) if second else z,g.scale(14,omega) if second else z])
    g.output=rhs
    return g

def step(g,y,h,order):
    hbox=interval(0,h); point=interval(h)
    tube=[(a-S//1000,b+S//1000) for a,b in y]
    for _ in range(12):
        slopes=[v[1] for v in g.eval(tube,1)]
        image=[add(a,mul(hbox,b)) for a,b in zip(y,slopes)]
        if all(a<c and d<b for (a,b),(c,d) in zip(tube,image)):
            break
        tube=[(min(a,c)-max(S//10000,(d-c)//8),max(b,d)+max(S//10000,(d-c)//8))
              for (a,b),(c,d) in zip(tube,image)]
    else:
        raise ArithmeticError('Picard tube not admitted')
    terms=g.eval(y,order)
    tail=g.eval(tube,order+1)
    final=[]
    for series,r in zip(terms,tail):
        v=r[-1]
        for c in reversed(series):v=add(c,mul(point,v))
        final.append(v)
    return final

def _arc(bounds):
    # Rational half-angle chart u = tan(phi/2) on [-1,1], or 3-tuple (quadrant, a, b)
    # rotating the chart by quadrant * pi/2 (quadrant in 0..3) to cover the full circle.
    if len(bounds)==3:
        quad,a,b=bounds
        if type(quad) is not int or quad not in (0,1,2,3):
            raise ValueError('invalid phase chart quadrant')
        c,s=_arc((a,b))
        if quad==0: return c,s
        if quad==1: return neg(s),c
        if quad==2: return neg(c),neg(s)
        return s,neg(c)
    a,b=map(Q,bounds)
    if not -1<=a<=b<=1:
        raise ValueError('phase outside half-angle chart')
    def cosine(v):return (1-v*v)/(1+v*v)
    def sine(v):return 2*v/(1+v*v)
    return (interval(min(cosine(a),cosine(b)),1 if a<=0<=b else max(cosine(a),cosine(b))),
            interval(sine(a),sine(b)))


def integrate(*,T=8,overlap=Q(1,2),rate=('1','1'),phase=(Q(1),Q(0)),
              h=Q(1,5),order=12,max_steps=4000,seed_scale=(1,1),phase_chart=None):
    if (type(T) is not int or not 1<=T<=32 or not 0<=Q(overlap)<=1 or
        len(phase)!=2 or sum(Q(x)**2 for x in phase)!=1 or
        type(order) is not int or not 5<=order<=16 or
        not 0<Q(h)<=Q(1,4) or type(max_steps) is not int or not 1<=max_steps<=10000):
        raise ValueError('invalid integration settings')
    rate=interval(*rate)
    if not 0<rate[0]<=rate[1]<=2*S:raise ValueError('rate range outside model')
    phase=tuple(map(Q,phase)); delay=T*(1-Q(overlap)); end=T+delay
    if phase_chart is not None:
        if phase!=(1,0):raise ValueError('choose point phase or chart')
        phase=_arc(phase_chart)
    s0,s1=map(Q,seed_scale)
    if not 0<=s0<=s1<=2:raise ValueError('invalid preparation amplitude')
    amp=mul(sqrt_q(Q(1,40)),interval(s0,s1))
    y=[ONE,ZERO,ZERO,ZERO,amp,ZERO,ZERO,ZERO,amp,ZERO,
       ZERO,ZERO,ONE,ZERO,ONE,ZERO]
    edges=sorted({Q(0),delay,Q(T),end})
    count=0
    for start,stop in zip(edges,edges[1:]):
        if start==delay:y[14:16]=[ONE,ZERO]
        g=graph(T,rate,phase,start<T,delay<=start<end)
        t=start
        while t<stop:
            dt=min(Q(h),stop-t)
            if count>=max_steps:raise ArithmeticError('step budget exhausted')
            y=step(g,y,dt,order)
            if any(b-a>4*S for a,b in y):
                raise ArithmeticError('enclosure too wide')
            t+=dt;count+=1
    n=[add(square(y[i]),square(y[i+1])) for i in range(0,10,2)]
    bare=sum_i(mul(x,interval(f)) for x,f in zip(n,(4,2,2,1,1)))
    total=add(bare,y[11])
    initial=interval(4+Q(3,40)*s0*s0,4+Q(3,40)*s1*s1)
    if not total[0]<=initial[0]<=initial[1]<=total[1]:
        raise ArithmeticError('bare energy ledger outside enclosure')
    return dict(scale=S,steps=count,target=add(n[3],n[4]),signed_work=y[10],loss=y[11],
                bare=bare,ledger=total,amplitudes=y[:10],physical_success=False)


def cover_rate(rate,*,T=8,overlap=Q(1,2),phase=(1,0),max_width=Q(1,10),cells=32):
    """Cover a continuous rate interval, splitting wide or failed cells.

    A partial receipt lists the pending cells and makes no global claim.
    The width criterion applies to each cell's target, not the global hull.
    """
    lo,hi=map(Q,rate)
    if not 0<lo<=hi<=2 or type(cells) is not int or not 1<=cells<=1024 or Q(max_width)<=0:
        raise ValueError('invalid cover')
    pending=[(lo,hi)]; approved=[]; tried=0
    while pending and tried<cells:
        a,b=pending.pop()
        tried+=1
        try:
            r=integrate(T=T,overlap=overlap,phase=phase,rate=(a,b))
        except ArithmeticError:
            r=None
        if r is not None and Q(r['target'][1]-r['target'][0],S)<=Q(max_width):
            approved.append(dict(rate=[str(a),str(b)],enclosure=r));continue
        if a==b:
            pending.append((a,b));break
        mid=(a+b)/2
        pending.extend(((a,mid),(mid,b)))
    intervals=sorted((Q(r['rate'][0]),Q(r['rate'][1])) for r in approved)
    for (a,b),(c,d) in zip(intervals,intervals[1:]):
        if b>c:raise ArithmeticError('overlap in partition')
    result=dict(status='unresolved' if pending else 'covered',attempts=tried,
                pending=[list(map(str,p)) for p in pending],cells=approved,scale=S,
                model=dict(T=T,overlap=str(Q(overlap)),phase=list(map(str,phase)),rate=[str(lo),str(hi)]))
    if not pending:
        if not intervals or intervals[0][0]!=lo or intervals[-1][1]!=hi or any(
                b!=c for (_,b),(c,_) in zip(intervals,intervals[1:])):
            raise ArithmeticError('incomplete cover')
        result['hull']={k:[min(v['enclosure'][k][0] for v in approved),
                           max(v['enclosure'][k][1] for v in approved)]
                          for k in ('target','signed_work','loss','bare')}
    return result

def replay_cover(cover):
    """Regenerate each interval from the pinned arithmetic, not its stored verdict."""
    if cover.get('status')!='covered' or cover.get('pending') or cover.get('scale')!=S:
        raise ValueError('incomplete cover')
    m=cover['model']
    a,b=map(Q,m['rate'])
    rows=sorted(cover['cells'],key=lambda x:Q(x['rate'][0]))
    intervals=[tuple(map(Q,r['rate'])) for r in rows]
    if (not intervals or intervals[0][0]!=a or intervals[-1][1]!=b
        or any(l>r for l,r in intervals) or any(r!=l for (_,r),(l,_) in zip(intervals,intervals[1:]))):
        raise ValueError('invalid cover')
    for cell in rows:
        want=integrate(T=m['T'],overlap=Q(m['overlap']),phase=tuple(map(Q,m['phase'])),rate=cell['rate'])
        # JSON normalizes tuples to lists; compare canonical serialization.
        import json
        if json.dumps(want,sort_keys=True)!=json.dumps(cell['enclosure'],sort_keys=True):
            raise ArithmeticError('changed interval receipt')
    hull={k:[min(v['enclosure'][k][0] for v in rows),max(v['enclosure'][k][1] for v in rows)]
          for k in ('target','signed_work','loss','bare')}
    if hull!=cover.get('hull'):raise ArithmeticError('changed cover hull')
    return len(rows)
