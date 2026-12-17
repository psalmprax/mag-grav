"""Planar linear magnetic diffusion screen; SI, exp(+i omega t), peak A_y.
Not a force solver or a hardware safety certification.
"""
from dataclasses import dataclass
import numpy as np

MU0 = 4*np.pi*1e-7


@dataclass(frozen=True)
class Layer:
    name: str
    thickness: float
    sigma: float
    mur: float
    density: float
    thermal_k: float

    def __post_init__(self):
        x = (self.thickness,self.sigma,self.mur,self.density,self.thermal_k)
        if not np.isfinite(x).all() or self.sigma < 0 or min(x[0],*x[2:]) <= 0:
            raise ValueError('invalid layer properties')


@dataclass(frozen=True)
class Result:
    reflection: complex
    transmission: complex
    relative_transmission: float
    loss_per_area: tuple
    input_flux: float
    areal_mass: float
    thermal_resistance: float


def screen(layers, k, omega, incident=1.):
    """One transverse spatial harmonic between two vacuum halfspaces.
    Magnetic quasistatics, real positive permeability, no displacement current.
    incident is peak vector potential at entrance (T m); no source backreaction.
    """
    layers = tuple(layers)
    if not 1 <= len(layers) <= 64 or not all(isinstance(x,Layer) for x in layers):
        raise ValueError('1..64 layers required')
    if not np.isfinite([k,omega,incident]).all() or k <= 0 or omega < 0 or incident < 0:
        raise ValueError('invalid excitation')
    if omega/(299792458*k) > .01:
        raise ValueError('outside quasistatic screening domain')
    total = sum(l.thickness for l in layers)
    if k*total > 100:
        raise ValueError('vacuum reference too attenuated')
    y = complex(k)
    stages = []
    for l in reversed(layers):
        q = np.sqrt(complex(k*k,omega*MU0*l.mur*l.sigma))
        Y = q/l.mur
        d = q*l.thickness
        if not np.isfinite(d) or d.real > 300:
            raise ValueError('outside supported diffusion range')
        e = np.exp(-2*d)
        den = 1+y/Y+(1-y/Y)*e
        t = 2*np.exp(-d)/den
        yin = Y*(1+y/Y-(1-y/Y)*e)/den
        stages.append((yin,y,t))
        y = yin
    r = (k-y)/(k+y)
    a = incident*(1+r)
    trans = 1+r
    losses = []
    def flux(v,admittance):
        return float(omega*abs(v)**2*admittance.imag/(2*MU0))
    entry = flux(a,y)
    for yin,yout,t in reversed(stages):
        b = a*t
        loss = flux(a,yin)-flux(b,yout)
        losses.append(loss)
        a = b
        trans *= t
    scale = max(abs(entry),sum(abs(x) for x in losses),1e-30)
    if not np.isfinite([entry,*losses,abs(trans),scale]).all() or min(losses) < -1e-10*scale:
        raise ArithmeticError('nonpassive or nonfinite numerical result')
    if abs(sum(losses)-entry) > 1e-10*scale:
        raise ArithmeticError('flux balance failed')
    return Result(r,trans,float(abs(trans)*np.exp(k*total)),tuple(losses),entry,
                  sum(l.density*l.thickness for l in layers),
                  sum(l.thickness/l.thermal_k for l in layers))


# Representative or illustrative values; not calibrated, particularly magnetite.
CU = Layer('Cu',.0005,58e6,1-9.6e-6,8930,401)
AL = Layer('Al',.0005,37e6,1+2.2e-5,2700,237)
BI = Layer('Bi',.0005,.9e6,1-1.7e-4,9780,8)
CER = Layer('ceramic',.0005,0,1,3900,25)
MAG = Layer('magnetite proxy',.0005,1e3,10,5200,5)


def candidates():
    return {'A':(CU,CER,AL), 'B':(MAG,CER,CU,CER,AL),
            'C':(CU,CER,AL,CER,BI), 'D':(MAG,CER,CU,CER,AL,CER,BI),
            'D-reverse':(BI,CER,AL,CER,CU,CER,MAG)}
