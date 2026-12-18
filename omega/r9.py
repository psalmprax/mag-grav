"""Canonical scalar evolution and scoped gravitational/interval controls.
All fields use declared normalized units. No vehicle or antigravity prediction.
"""
from fractions import Fraction as Q
from math import isfinite, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from omega.action import LIBRARY, rat
from omega.r8 import neighborhood


def coefficients(c):
    c=np.asarray(c,float)
    if c.shape!=(5,) or not np.isfinite(c).all() or min(c)<0:
        raise ValueError('five nonnegative canonical potential coefficients required')
    return c


def potential_gradient(q,c):
    a,b,d,e,f=c; x,y=q
    return a*x*x+b*y*y+d*x**4+e*x*x*y*y+f*y**4, np.array([2*a*x+4*d*x**3+2*e*x*y*y,2*b*y+2*e*x*x*y+4*f*y**3])


def state(q,p):
    q,p=np.asarray(q,float),np.asarray(p,float)
    if q.shape!=p.shape or q.ndim!=2 or q.shape[0]!=2 or not 4<=q.shape[1]<=4096 or not np.isfinite(q).all() or not np.isfinite(p).all():
        raise ValueError('two finite periodic field arrays required')
    return q,p


def grid(dx):
    if not isfinite(dx) or dx<=0: raise ValueError('positive grid spacing required')


def stress(q,p,c,dx):
    """Continuum T^munu sampled by centered spatial derivative, signature +---.
    Separate discrete Hamiltonian uses forward link differences.
    """
    q,p=state(q,p); c=coefficients(c); grid(dx)
    g=(np.roll(q,-1,axis=1)-np.roll(q,1,axis=1))/(2*dx)
    v,_=potential_gradient(q,c); k=np.sum(p*p,axis=0)/2; d=np.sum(g*g,axis=0)/2
    t=np.zeros((q.shape[1],4,4)); t[:,0,0]=k+d+v; t[:,1,1]=k+d-v
    t[:,0,1]=t[:,1,0]=-np.sum(p*g,axis=0); t[:,2,2]=t[:,3,3]=k-d-v
    if not np.isfinite(t).all(): raise ArithmeticError('nonfinite stress')
    return t


def energy(q,p,c,dx):
    q,p=state(q,p); c=coefficients(c); grid(dx)
    v,_=potential_gradient(q,c); g=(np.roll(q,-1,axis=1)-q)/dx
    out=float(dx*(np.sum(p*p+g*g)/2+np.sum(v)))
    if not isfinite(out): raise ArithmeticError('nonfinite energy')
    return out


def wave_step(q,p,c,dx,dt):
    """Staggered force evaluations (velocity Verlet), periodic 1D spatial grid.
    Conservative semidiscrete Hamiltonian; not exactly energy preserving in time.
    Linear CFL guard plus local potential-curvature guard, not nonlinear stability proof.
    """
    q,p=state(q,p); c=coefficients(c); grid(dx)
    if not isfinite(dt) or dt<=0 or dt>dx/2: raise ValueError('time step exceeds conservative wave CFL guard')
    def acceleration(u):
        x,y=np.max(abs(u),axis=1); a,b,d,e,f=c
        curvature=max(2*a+12*d*x*x+2*e*y*y+4*e*x*y,2*b+12*f*y*y+2*e*x*x+4*e*x*y)
        if dt*sqrt(4/dx**2+curvature)>=1.5: raise ValueError('local curvature step guard')
        return (np.roll(u,1,axis=1)+np.roll(u,-1,axis=1)-2*u)/dx**2-potential_gradient(u,c)[1]
    h=p+dt*acceleration(q)/2; u=q+dt*h; v=h+dt*acceleration(u)/2
    return state(u,v)


def flrw(q,p,c,kappa,duration,*,rtol=1e-10):
    """Spatially flat expanding FLRW with homogeneous canonical fields, no other matter.
    Integrate independent Raychaudhuri Hdot and monitor Friedmann constraint.
    kappa=8*pi*G in a consistent normalized c=1 unit system.
    """
    q,p=np.asarray(q,float),np.asarray(p,float); c=coefficients(c)
    if q.shape!=(2,) or p.shape!=(2,) or not np.isfinite([*q,*p]).all() or not all(isfinite(x) and x>0 for x in (kappa,duration,rtol)) or rtol>1e-6:
        raise ValueError('invalid homogeneous initial state')
    V,_=potential_gradient(q,c); rho=float(p@p/2+V); H=sqrt(kappa*rho/3)
    def rhs(t,y):
        q,p,H=y[:2],y[2:4],y[4]; _,g=potential_gradient(q,c)
        return np.r_[p,-3*H*p-g,-kappa*(p@p)/2,H]
    sol=solve_ivp(rhs,(0,duration),np.r_[q,p,H,0.],rtol=rtol,atol=rtol/100,t_eval=np.linspace(0,duration,101))
    if not sol.success or not np.isfinite(sol.y).all(): raise ArithmeticError('FLRW integration failure')
    q,p,H,log_a=sol.y[:2],sol.y[2:4],sol.y[4],sol.y[5]
    V,_=potential_gradient(q,c); rho=np.sum(p*p,axis=0)/2+V
    residual=3*H*H-kappa*rho
    if np.max(abs(residual))>100*rtol*max(1e-12,kappa*float(rho[0])) or min(H)<-100*rtol*max(1.,abs(H[0])):
        raise ArithmeticError('Friedmann constraint failure')
    return dict(time=sol.t,field=q,velocity=p,H=H,log_a=log_a,density=rho,constraint=residual,accel_over_a=H*H-kappa*np.sum(p*p,axis=0)/2,physical_success=False)


def robust_curvature(terms,vertices,r,s):
    """Sufficient uniform Hessian bound over convex hull of declared coefficient vertices.
    Does not authenticate vertices as complete measurement-feasible polytope.
    """
    terms,vertices=tuple(terms),tuple(vertices)
    if not 1<=len(terms)<=3 or len(set(terms))!=len(terms) or any(t not in LIBRARY for t in terms) or not 1<=len(vertices)<=128:
        raise ValueError('bounded coefficient hull required')
    r,s=tuple(r),tuple(s); bounds=[]
    for v in vertices:
        v=tuple(map(rat,v))
        if len(v)!=len(terms): raise ValueError('wrong vertex dimension')
        result=neighborhood(tuple((t,c) for t,c in zip(terms,v) if c),r,s)
        bounds.append(result['hessian'])
    a,b,c=tuple((min(x[i][0] for x in bounds),max(x[i][1] for x in bounds)) for i in range(3))
    det=a[0]*c[0]-max(map(abs,b))**2 if min(a[0],c[0])>0 else None
    return dict(hessian=(a,b,c),determinant_lower=det,uniform_positive=det is not None and det>0,physical_success=False)


def semidiscrete_balance(q,p,c,dx):
    """Local Hamiltonian energy rate plus outward link-flux divergence."""
    q,p=state(q,p); c=coefficients(c); grid(dx)
    g=(np.roll(q,-1,axis=1)-q)/dx
    _,grad=potential_gradient(q,c)
    acc=(np.roll(q,-1,axis=1)+np.roll(q,1,axis=1)-2*q)/dx**2-grad
    pd=(np.roll(p,-1,axis=1)-p)/dx
    rate=np.sum(p*acc+grad*p+g*pd,axis=0)
    flux=-np.sum(g*np.roll(p,-1,axis=1),axis=0)
    residual=rate+(flux-np.roll(flux,1))/dx
    if not np.isfinite(residual).all(): raise ArithmeticError('nonfinite energy balance')
    return residual


def recovered_coefficients(train,holdout):
    """Replay R8 source-law discovery before constructing numeric field coefficients.
    Ambiguous or absent held-out matches fail closed. No empirical provenance claim.
    """
    from omega.r8 import discover_fields
    candidates=[d for d in discover_fields(train,holdout) if d['holdout']]
    if len(candidates)!=1: raise ValueError('unique validated synthetic model required')
    d=candidates[0]; c=[Q(0)]*5
    for i,v in zip(d['support'],d['coefficients']): c[i]=v
    return tuple(c)
