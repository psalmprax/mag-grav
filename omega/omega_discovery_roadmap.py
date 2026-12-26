"""Experimental passive-control, inverse-law and prospective probe design.

Simulated mechanical load, not a physical energy or gravity experiment.
"""
from fractions import Fraction
from itertools import combinations
import math
import numpy as np


def passive_trajectory(mass,stiffness,damping,load,*,x0=1.,v0=0.,dt=.02,steps=250):
    p=tuple(float(v) for v in (mass,stiffness,damping,load,x0,v0,dt))
    if not all(math.isfinite(v) and abs(v)<=1e100 for v in p) or p[0]<1e-100 or p[1]<=0 or p[2]<0 or p[3]<0 or p[6]<=0 or type(steps) is not int or not 1<=steps<=20000:raise ValueError('passive trajectory')
    m,k,d,g,x,v,h=p;state=np.array([x,v]);A=np.array([[0,1.],[-k/m,-(d+g)/m]]);I=np.eye(2)
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        transition=np.linalg.solve(I-h*A/2,I+h*A/2)
    if not np.isfinite(transition).all():raise ValueError('nonfinite transition')
    path=[state.tolist()]
    for _ in range(steps):
        state=transition@state
        if not np.isfinite(state).all():raise ValueError('nonfinite state')
        path.append(state.tolist())
    return {'mass':m,'stiffness':k,'damping':d,'load':g,'dt':h,'path':path}


def audit_passivity(record):
    """Independent midpoint residual and mechanical energy bookkeeping."""
    m,k,d,g,h=(float(record[key]) for key in ('mass','stiffness','damping','load','dt'))
    p=np.asarray(record['path'],float)
    if p.ndim!=2 or p.shape[1]!=2 or not 2<=len(p)<=20001 or not np.isfinite(p).all() or not all(math.isfinite(v) for v in (m,k,d,g,h)) or min(m,k,h)<=0 or min(d,g)<0:raise ValueError('record')
    mid=(p[:-1]+p[1:])/2;dx=np.diff(p,axis=0);energy=.5*k*p[:,0]**2+.5*m*p[:,1]**2
    dissipated=h*d*mid[:,1]**2;extracted=h*g*mid[:,1]**2
    error=np.max(np.abs(np.diff(energy)+dissipated+extracted));residual=np.max(np.abs(np.column_stack([dx[:,0]-h*mid[:,1],m*dx[:,1]+h*(k*mid[:,0]+(d+g)*mid[:,1])])))
    if not np.isfinite(energy).all() or not np.isfinite(dissipated).all() or not np.isfinite(extracted).all() or not math.isfinite(error) or not math.isfinite(residual):raise ValueError('nonfinite audit')
    return {'initial_energy':float(energy[0]),'terminal_energy':float(energy[-1]),'load_mechanical_energy':float(extracted.sum()),'internal_dissipation':float(dissipated.sum()),'max_energy_balance_error':float(error),'max_equation_residual':float(residual),'total_energy_balance_error':float(abs(energy[-1]-energy[0]+dissipated.sum()+extracted.sum()))}


def fit_inverse_power(radii,acceleration,powers=(0,1,2,3,4)):
    if len(radii)!=len(acceleration) or len(radii)<2 or any(Fraction(r)<=0 for r in radii) or not powers or any(type(p) is not int or not 0<=p<=8 for p in powers):raise ValueError('samples')
    r=tuple(map(Fraction,radii));y=tuple(map(Fraction,acceleration));out=[]
    for p in powers:
        f=[x**(-p) for x in r];k=sum(x*z for x,z in zip(f,y))/sum(x*x for x in f)
        loss=sum((k*x-z)**2 for x,z in zip(f,y));out.append((loss,p,k))
    return tuple(sorted(out))


def probe_panel(predictions,budget):
    """Maximize minimum cumulative squared separation of model predictions.

    No observations enter this design. Bound panel/number of hypotheses.
    """
    a=np.asarray(predictions,float)
    if a.ndim!=2 or not 2<=a.shape[0]<=32 or not 1<=a.shape[1]<=256 or not np.isfinite(a).all() or np.max(np.abs(a))>1e100 or type(budget) is not int or not 1<=budget<=a.shape[1]:raise ValueError('panel')
    pairs=np.asarray([(a[i]-a[j])**2 for i,j in combinations(range(len(a)),2)])
    selected=[];scores=np.zeros(len(pairs))
    for _ in range(budget):
        x=max((j for j in range(a.shape[1]) if j not in selected),key=lambda j:(float(np.min(scores+pairs[:,j])),float(np.sum(scores+pairs[:,j])),-j))
        selected.append(x);scores+=pairs[:,x]
    return {'probes':tuple(selected),'minimum_pair_separation_squared':float(np.min(scores))}


def falsify(predictions,observations,indices,error_bound):
    """Retain models only if all measured errors lie within the declared bound."""
    a=np.asarray(predictions,float);y=np.asarray(observations,float);idx=tuple(indices)
    if a.ndim!=2 or y.shape!=(a.shape[1],) or not np.isfinite(a).all() or not np.isfinite(y).all() or not math.isfinite(error_bound) or error_bound<0 or not idx or len(set(idx))!=len(idx) or any(type(i) is not int or not 0<=i<a.shape[1] for i in idx):raise ValueError('falsification panel')
    residual=np.max(np.abs(a[:,idx]-y[list(idx)]),axis=1)
    return tuple(int(i) for i in np.flatnonzero(residual<=error_bound))
