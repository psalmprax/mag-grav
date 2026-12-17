"""Localized gravitational and 3D canonical-field controls; no lift claim."""
from math import isfinite, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp, quad

G = 6.67430e-11
C = 299792458.


def coeff(c):
    c = np.asarray(c, float)
    if c.shape != (5,) or not np.isfinite(c).all() or min(c) < 0:
        raise ValueError('five nonnegative coefficients required')
    return c


def potential(q, c):
    a,b,d,e,f = c; x,y = q
    return a*x*x+b*y*y+d*x**4+e*x*x*y*y+f*y**4, np.array([2*a*x+4*d*x**3+2*e*x*y*y,2*b*y+2*e*x*x*y+4*f*y**3])


def state(q,p,dx):
    q,p = np.asarray(q,float),np.asarray(p,float)
    if q.shape != p.shape or q.ndim != 4 or q.shape[0] != 2 or any(not 4<=n<=64 for n in q.shape[1:]) or not np.isfinite(q).all() or not np.isfinite(p).all() or not isfinite(dx) or dx<=0:
        raise ValueError('bounded finite 3D periodic grid required')
    return q,p


def energy(q,p,c,dx):
    q,p=state(q,p,dx); c=coeff(c)
    V,_=potential(q,c)
    E=np.sum(p*p)/2+np.sum(V)
    for i in (1,2,3): E+=np.sum(((np.roll(q,-1,axis=i)-q)/dx)**2)/2
    result=float(E*dx**3)
    if not isfinite(result): raise ArithmeticError('nonfinite energy')
    return result


def step(q,p,c,dx,dt):
    """Periodic 3D velocity Verlet, bounded step guard; normalized c_light=1."""
    q,p=state(q,p,dx); c=coeff(c)
    if not isfinite(dt) or dt<=0 or dt>dx/4: raise ValueError('CFL guard')
    def accel(u):
        x,y=np.max(abs(u),axis=(1,2,3)); a,b,d,e,f=c
        curvature=max(2*a+12*d*x*x+2*e*y*y+4*e*x*y,2*b+12*f*y*y+2*e*x*x+4*e*x*y)
        if not isfinite(curvature) or dt*sqrt(12/dx**2+curvature)>=1.5: raise ValueError('curvature guard')
        lap=sum(np.roll(u,1,axis=i)+np.roll(u,-1,axis=i)-2*u for i in (1,2,3))/dx**2
        return lap-potential(u,c)[1]
    h=p+dt*accel(q)/2; v=q+dt*h; w=h+dt*accel(v)/2
    return state(v,w,dx)


def stress(q,p,c,dx):
    """Sample continuum contravariant T, Minkowski (+---), centered gradients."""
    q,p=state(q,p,dx); c=coeff(c)
    d=np.stack([p]+[-(np.roll(q,-1,axis=i)-np.roll(q,1,axis=i))/(2*dx) for i in (1,2,3)],axis=0)
    V,_=potential(q,c)
    L=(np.sum(d[0]**2,axis=0)-np.sum(d[1:]**2,axis=(0,1)))/2-V
    T=np.einsum('ai...,bi...->...ab',d,d)-L[...,None,None]*np.diag([1.,-1.,-1.,-1.])
    if not np.isfinite(T).all(): raise ArithmeticError('nonfinite stress')
    return T


def spherical_initial(amplitudes,radius,c,rtol=1e-10):
    """Time-symmetric compact scalar initial data in areal coordinates, G=c=1.
    Solve Hamiltonian constraint only; not a static equilibrium or time evolution.
    """
    a=np.asarray(amplitudes,float); c=coeff(c)
    if a.shape!=(2,) or not np.isfinite(a).all() or not isfinite(radius) or radius<=0 or not isfinite(rtol) or not 1e-13<=rtol<=1e-8:
        raise ValueError('invalid spherical data')
    vmax=float(potential(abs(a),c)[0]); rho_max=8*float(a@a)/radius**2+vmax
    compact_bound=8*pi*radius**2*rho_max/3
    if not isfinite(compact_bound) or compact_bound>=.5: raise ValueError('outside conservative untrapped domain')
    def profile(r):
        x=r/radius; return a*(1-x*x)**2,-4*a*x*(1-x*x)/radius
    def density(r,m):
        q,d=profile(r); A=1-2*m/r if r else 1.
        return float(A*(d@d)/2+potential(q,c)[0])
    def rhs(r,y): return [4*pi*r*r*density(r,y[0])]
    scale=max(rho_max*radius**3,1e-30)
    sol=solve_ivp(rhs,(0,radius),[0.],rtol=rtol,atol=rtol*scale/100,dense_output=True,max_step=radius/32)
    if not sol.success: raise ArithmeticError('constraint integration failure')
    r=np.linspace(0,radius,129); m=sol.sol(r)[0]; A=np.ones_like(r); A[1:]-=2*m[1:]/r[1:]
    check=quad(lambda x:4*pi*x*x*density(x,float(sol.sol(x)[0])),0,radius,epsabs=rtol*scale,epsrel=rtol*10,limit=100)[0]
    residual=float(m[-1]-check)
    if not np.isfinite(m).all() or min(A)<=0 or min(m)<0 or abs(residual)>100*rtol*scale:
        raise ArithmeticError('invalid numerical constraint solution')
    return dict(radius=r,mass=m,metric_A=A,exterior_mass=float(m[-1]),compactness_upper=compact_bound,mass_residual=residual,physical_success=False)


def energy_source_control(joules,distance,target_accel=9.81):
    """SI Newtonian point-source scale from additional E/c^2, exterior far field only."""
    if not all(isfinite(x) and x>0 for x in (joules,distance,target_accel)): raise ValueError('positive quantities required')
    mass=joules/C**2; g=G*mass/distance**2
    required=target_accel*distance**2*C**2/G
    if not all(isfinite(x) for x in (mass,g,required)): raise ValueError('unsupported scale')
    return dict(added_mass_kg=mass,attractive_acceleration=g,energy_for_equal_attraction_J=required,fraction=g/target_accel,physical_success=False)


def force_ledger(masses,positions,external_mass,external_position):
    """Newtonian point masses in SI; separate onboard and external forces."""
    m=np.asarray(masses,float); x=np.asarray(positions,float); y=np.asarray(external_position,float)
    if m.ndim!=1 or not 1<=len(m)<=256 or x.shape!=(len(m),3) or y.shape!=(3,) or not np.isfinite(m).all() or min(m)<=0 or not np.isfinite(x).all() or not np.isfinite(y).all() or not isfinite(external_mass) or external_mass<=0:
        raise ValueError('invalid mass distribution')
    d=x[None,:,:]-x[:,None,:]; r=np.linalg.norm(d,axis=-1); np.fill_diagonal(r,np.inf)
    e=y-x; s=np.linalg.norm(e,axis=-1)
    if np.any(r==0) or np.any(s==0): raise ValueError('coincident point sources')
    internal=G*m[:,None]*m[None,:]/r**3
    pair=internal[...,None]*d
    F=G*m[:,None]*external_mass*e/s[:,None]**3
    own=np.sum(pair,axis=1); net=np.sum(F,axis=0); residual=np.sum(own,axis=0)
    if not np.isfinite(pair).all() or not np.isfinite(F).all() or not np.isfinite(net).all() or not isfinite(float(sum(m))): raise ArithmeticError('unsupported force scale')
    return dict(internal_forces=own,external_forces=F,internal_residual=residual,external_reaction=-net,com_acceleration=net/sum(m),physical_success=False)
