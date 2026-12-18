"""Localized spherical evolution and exact robust equilibrium certificates.
Geometric units G=c=1 for spherical dynamics; no physical lift claim.
"""
from fractions import Fraction as Q
from math import isfinite, pi
import numpy as np


def inputs(q,p,dr,c):
    q,p,c=np.asarray(q,float),np.asarray(p,float),np.asarray(c,float)
    if q.shape!=p.shape or q.ndim!=2 or q.shape[0]!=2 or not 16<=q.shape[1]<=1024 or not np.isfinite(q).all() or not np.isfinite(p).all() or not isfinite(dr) or dr<=0 or c.shape!=(5,) or not np.isfinite(c).all() or min(c)<0:
        raise ValueError('bounded spherical state required')
    return q,p,c


def potential(q,c):
    x,y=q; a,b,d,e,f=c
    return a*x*x+b*y*y+d*x**4+e*x*x*y*y+f*y**4,np.array([2*a*x+4*d*x**3+2*e*x*y*y,2*b*y+2*e*x*x*y+4*f*y**3])


def constraints(q,p,dr,c):
    """Polar-areal radial constraints, p=a/alpha times coordinate time derivative.
    Midpoint mass integration; reflecting outer field boundary, fixed lapse normalization.
    """
    q,p,c=inputs(q,p,dr,c); n=q.shape[1]
    edges=np.arange(n+1)*dr; r=(edges[:-1]+edges[1:])/2
    vol=(edges[1:]**3-edges[:-1]**3)/3
    D=np.zeros((2,n+1)); D[:,1:-1]=np.diff(q,axis=1)/dr
    phi=(D[:,:-1]+D[:,1:])/2
    K=np.sum(phi*phi+p*p,axis=0)/2; V,_=potential(q,c)
    B=4*pi*vol*(K+V); C=8*pi*vol*K/r
    m=np.zeros(n+1)
    for i in range(n): m[i+1]=(m[i]*(1-C[i]/2)+B[i])/(1+C[i]/2)
    mid=(m[:-1]+m[1:])/2; A=1-2*mid/r; edgeA=1-2*m[-1]/edges[-1]
    if not np.isfinite(m).all() or min(m)<0 or min(A)<=.5 or edgeA<=.5 or np.any(np.diff(m)<-1e-14*max(1.,m[-1])):
        raise ValueError('outside weak untrapped numerical domain')
    pressure=A*K-V
    loggrad=(mid/r**2+4*pi*r*pressure)/A
    logalpha=np.log(edgeA)/2-dr*(np.cumsum(loggrad[::-1])[::-1]-loggrad/2)
    alpha=np.exp(logalpha); speed=alpha*np.sqrt(A)
    rho=A*K+V
    residual=np.diff(m)-4*pi*vol*rho
    if not np.isfinite(speed).all() or min(speed)<=0 or not np.isfinite(residual).all(): raise ArithmeticError('nonfinite metric')
    return dict(r=r,edges=edges,volume=vol,derivative=D,mass=m,A=A,alpha=alpha,speed=speed,rho=rho,mass_residual=residual)


def rhs(q,p,dr,c,dt=None):
    q,p,c=inputs(q,p,dr,c); d=constraints(q,p,dr,c)
    speed=d['speed']; edge=d['edges']; v=d['volume']
    if dt is not None and dt*max(speed)/dr>.25: raise ValueError('radial CFL guard')
    face=np.zeros(len(edge)); face[1:-1]=(speed[:-1]+speed[1:])/2
    flux=d['derivative']*face*edge**2
    _,grad=potential(q,c)
    return speed*p,np.diff(flux,axis=1)/v-d['alpha']/np.sqrt(d['A'])*grad


def step(q,p,dr,c,dt):
    """RK4 method of lines; resolve radial constraints at every stage."""
    q,p,c=inputs(q,p,dr,c)
    if not isfinite(dt) or dt<=0 or dt>dr/4: raise ValueError('invalid time step')
    a,b=rhs(q,p,dr,c,dt)
    d,e=rhs(q+dt*a/2,p+dt*b/2,dr,c,dt)
    f,g=rhs(q+dt*d/2,p+dt*e/2,dr,c,dt)
    h,j=rhs(q+dt*f,p+dt*g,dr,c,dt)
    u=q+dt*(a+2*d+2*f+h)/6; v=p+dt*(b+2*e+2*g+j)/6
    constraints(u,v,dr,c)
    return u,v


def rat(x):
    if type(x) not in (int,Q): raise ValueError('rational input required')
    x=Q(x)
    if max(x.numerator.bit_length(),x.denominator.bit_length())>128: raise ValueError('input too large')
    return x


def derivative(terms,i,j):
    out=[]
    for c,n,m in terms:
        for k in range(i): c*=n-k
        for k in range(j): c*=m-k
        if c: out.append((c,n-i,m-j))
    return out


def enclosure(terms,r,s):
    lo=hi=Q(0)
    for c,n,m in terms:
        a,b=sorted(x**n for x in r); d,e=sorted(x**m for x in s)
        x,y=sorted((c*a*d,c*b*e)); lo+=x; hi+=y
    return lo,hi


def robust_equilibrium(support,vertices,center,radius,curvature):
    """Certify interior minimizer and energy barrier for each supplied coefficient hull member.
    Uses Euclidean ball within a bounding box, sufficient shifted-Hessian test.
    Not a certificate of the coefficient hull provenance or of physical hover.
    """
    support,vertices=tuple(support),tuple(vertices); r,s=map(rat,center); a,lam=rat(radius),rat(curvature)
    if not 1<=len(support)<=3 or len(set(support))!=len(support) or any(type(t)!=tuple or len(t)!=2 or any(type(x)!=int for x in t) or not -3<=t[0]<=2 or not 0<=t[1]<=2 or t==(0,0) for t in support) or not 1<=len(vertices)<=128 or not 0<a<min(r,s,1-s) or lam<=0: raise ValueError('invalid domain')
    H=[]; grad=[]
    for v in vertices:
        v=tuple(map(rat,v))
        if len(v)!=len(support): raise ValueError('wrong vertex size')
        terms=[(Q(-1),-1,0)]+[(c,n,m) for (n,m),c in zip(support,v)]
        H.append([enclosure(derivative(terms,i,j),(r-a,r+a),(s-a,s+a)) for i,j in ((2,0),(1,1),(0,2))])
        grad.append([enclosure(derivative(terms,i,j),(r,r),(s,s))[0] for i,j in ((1,0),(0,1))])
    A,B,C=[(min(h[k][0] for h in H),max(h[k][1] for h in H)) for k in range(3)]
    det=(A[0]-lam)*(C[0]-lam)-max(map(abs,B))**2
    positive=A[0]>lam and C[0]>lam and det>0
    g=sum(max(abs(x[k]) for x in grad) for k in (0,1))
    barrier=lam*a*a/2-g*a
    return dict(curvature_certified=positive,gradient_norm_upper=g,boundary_energy_lower=barrier if positive else None,interior_minimum_certified=positive and barrier>0,physical_success=False)
