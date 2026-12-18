"""Aligned anisotropic passive planar screen; SI peak phasors, exp(+i omega t).
No magnetoelectric coupling, force, or hardware safety certification.
"""
from dataclasses import dataclass, replace
from math import fsum, pi, isfinite
import numpy as np

MU0 = 4*pi*1e-7


@dataclass(frozen=True)
class Material:
    name: str
    density: float
    sigma_y: float
    mu_x: float
    mu_z: float
    thermal_z: float

    def __post_init__(self):
        a=(self.density,self.sigma_y,self.mu_x,self.mu_z,self.thermal_z)
        if not all(map(isfinite,a)) or self.sigma_y<0 or min(a[0],*a[2:])<=0:
            raise ValueError('invalid material')


# Representative values or explicit screening proxies, not certified grades.
CU=Material('Cu',8930,58e6,1-9.6e-6,1-9.6e-6,401)
AL=Material('Al',2700,37e6,1+2.2e-5,1+2.2e-5,237)
BI=Material('Bi',9780,.9e6,1-170e-6,1-170e-6,8)
CER=Material('alumina',3900,0,1,1,25)
ALN=Material('AlN',3300,0,1,1,170)
MAG=Material('magnetite proxy',5200,1e3,10,10,5)
NIZN=Material('NiZn proxy',5000,.01,100,100,4)
MNZN=Material('MnZn proxy',4800,1,1000,1000,4)
# c-axis along z, x, or y; conductivity is the y component, thermal along z.
GRAPHITE_Z=Material('graphite c-z',2200,2e5,1-85e-6,1-450e-6,6)
GRAPHITE_X=Material('graphite c-x',2200,2e5,1-450e-6,1-85e-6,1000)
GRAPHITE_Y=Material('graphite c-y',2200,20,1-85e-6,1-85e-6,1000)
# 50 vol% randomly oriented particles, linear susceptibility mixing only.
COMPOSITE=Material('insulated graphite proxy',1700,1,1-310e-6/3,1-310e-6/3,1)


@dataclass(frozen=True)
class Response:
    transmission: complex
    reflection: complex
    absorbed: float
    mass: float
    thermal_resistance: float


def response(stack,k,omega,incident=.001):
    """A_y harmonic with diagonal mu and conductivity; vacuum on both sides."""
    stack=tuple(stack)
    if not 1<=len(stack)<=64 or not all(isinstance(m,Material) and isfinite(d) and d>0 for m,d in stack):
        raise ValueError('invalid stack')
    if not all(map(isfinite,(k,omega,incident))) or k<=0 or omega<0 or incident<0 or omega/(299792458*k)>.01:
        raise ValueError('outside excitation domain')
    y=complex(k); t=1+0j
    for m,d in reversed(stack):
        q=np.sqrt(complex(k*k*m.mu_x/m.mu_z,omega*MU0*m.mu_x*m.sigma_y))
        if not np.isfinite(q*d) or (q*d).real>300:
            raise ValueError('outside diffusion domain')
        Y=q/m.mu_x; e=np.exp(-2*q*d)
        den=1+y/Y+(1-y/Y)*e
        t*=2*np.exp(-q*d)/den
        y=Y*(1+y/Y-(1-y/Y)*e)/den
    r=(k-y)/(k+y); t*=1+r
    absorbed=omega*abs(incident*(1+r))**2*y.imag/(2*MU0)
    if not np.isfinite([abs(t),abs(r),absorbed]).all() or absorbed<0:
        raise ArithmeticError('nonfinite or nonpassive response')
    return Response(t,r,float(absorbed),fsum(m.density*d for m,d in stack),fsum(d/m.thermal_z for m,d in stack))


def matched(extra=(),insulator=CER):
    """Fixed 1.5 mm / 7.765 kg/m2; equal 0.15 mm extra and separator layers.
    No extra uses 0.5 mm separator. Remaining thickness allocated to Cu/Al.
    """
    extra=tuple(extra)
    if len(extra)>3 or not all(isinstance(x,Material) for x in extra):
        raise ValueError('0..3 additional materials required')
    sep=.00015 if extra else .0005
    tail=[(insulator,sep)]
    for m in extra: tail.extend(((m,.00015),(insulator,sep)))
    t=.0015-fsum(d for m,d in tail)
    mass=7.765-fsum(m.density*d for m,d in tail)
    cu=(mass-AL.density*t)/(CU.density-AL.density); al=t-cu
    if min(cu,al)<=0: raise ValueError('infeasible mass/thickness match')
    return ((CU,cu),*tail,(AL,al))


def ablate(stack,name,property_name):
    """Change only named magnetic or electrical properties, not thickness/mass."""
    if property_name not in ('magnetic','conductive') or not any(m.name==name for m,d in stack):
        raise ValueError('unknown ablation')
    return tuple((replace(m,mu_x=1,mu_z=1) if property_name=='magnetic' else replace(m,sigma_y=0),d) if m.name==name else (m,d) for m,d in stack)


def benchmark():
    families={'A':(), 'Bi':(BI,), 'graphite-z':(GRAPHITE_Z,), 'graphite-x':(GRAPHITE_X,),
              'graphite-y':(GRAPHITE_Y,), 'composite':(COMPOSITE,), 'magnetite':(MAG,),
              'NiZn':(NIZN,), 'MnZn':(MNZN,), 'Bi+graphite':(BI,GRAPHITE_Z)}
    return {name:response(matched(extra),100,2*pi*1000) for name,extra in families.items()}
