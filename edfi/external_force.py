"""Planar current sheet, passive stack and conducting halfspace; SI peak phasors."""
from dataclasses import dataclass
from math import isfinite, pi, fsum
import numpy as np
from edfi.material_screen import Material, MU0, matched, BI, GRAPHITE_Z, MAG, ALN


@dataclass(frozen=True)
class Result:
    pressure: float
    ground_power: float
    stack_power: float
    sheet_power: float
    input_power: float
    force_per_watt: float
    mass: float


def solve(stack, k, omega, gap, sigma, sheet_r, current=1.):
    """Mean vertical repulsive pressure on complete upper assembly.

    z points toward ground. Infinite harmonic sheet K_y, vacuum above,
    nonmagnetic halfspace below. Real sheet resistance in ohms/square.
    No edges, radiation, converter loss, or magnetic loss. Ground fixed.
    """
    stack=tuple(stack)
    if len(stack)>64 or not all(isinstance(m,Material) and isfinite(d) and d>0 for m,d in stack):
        raise ValueError('invalid stack')
    if not all(map(isfinite,(k,omega,gap,sigma,sheet_r,current))) or min(k,omega,gap,sheet_r)<=0 or sigma<0 or current<=0:
        raise ValueError('invalid parameters')
    if omega/(299792458*k)>.01 or (sigma>0 and omega/(MU0*299792458**2*sigma)>.01):
        raise ValueError('outside quasistatic domain')
    b=omega*MU0*sigma
    q=np.sqrt(complex(k*k,b)); y=q; stages=[]
    modes=[(np.sqrt(complex(k*k*m.mu_x/m.mu_z,omega*MU0*m.mu_x*m.sigma_y)),m.mu_x,d) for m,d in stack]+[(complex(k),1.,gap)]
    for p,mu,d in reversed(modes):
        if not np.isfinite(p*d) or (p*d).real>300:
            raise ValueError('outside diffusion domain')
        Y=p/mu; e=np.exp(-2*p*d)
        den=1+y/Y+(1-y/Y)*e
        t=2*np.exp(-p*d)/den
        yin=Y*(1+y/Y-(1-y/Y)*e)/den
        stages.append((yin,y,t)); y=yin
    a=MU0*current/(k+y)
    total_abs=-omega*current*a.imag/2
    flux=lambda v,adm: omega*abs(v)**2*adm.imag/(2*MU0)
    losses=[]
    for yin,yout,t in reversed(stages):
        out=a*t
        losses.append(flux(a,yin)-flux(out,yout)); a=out
    ground=flux(a,q); stack_loss=fsum(losses[:-1]); sheet=.5*sheet_r*current**2
    scale=max(abs(total_abs),abs(ground),abs(stack_loss),1e-30)
    if min([ground,*losses]) < -1e-9*scale or abs(fsum(losses)+ground-total_abs)>1e-9*scale:
        raise ArithmeticError('passivity or power balance failure')
    # Stable |q|^2-k^2; negative Tzz in gap gives upward force.
    pressure=abs(a)**2*b*(b/(np.hypot(k*k,b)+k*k))/(4*MU0)
    power=sheet+total_abs
    if not np.isfinite([pressure,power,ground,stack_loss]).all() or power<=0:
        raise ArithmeticError('invalid response')
    return Result(float(pressure),float(ground),float(stack_loss),sheet,float(power),float(pressure/power),fsum(m.density*d for m,d in stack))


def benchmark():
    families={'reference':matched(), 'Bi':matched((BI,)), 'Bi+graphite':matched((BI,GRAPHITE_Z)), 'magnetite':matched((MAG,)), 'Bi+graphite+AlN':matched((BI,GRAPHITE_Z),ALN)}
    return {name:solve(s,100,2*pi*1000,.01,1.,.01) for name,s in families.items()}
