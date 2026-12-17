"""EDFI-01: quasistatic induction reference models, SI units, not antigravity."""
from dataclasses import dataclass
from math import pi, sqrt, hypot, isfinite, exp
from cmath import sqrt as csqrt
from scipy.integrate import quad

MU0 = 4*pi*1e-7
C = 299792458.0
EPS0 = 1/(MU0*C*C)


def positive(*values):
    if any(not isfinite(x) or x <= 0 for x in values):
        raise ValueError('finite positive parameters required')


def pipe_drag(moment, radius, thickness, conductivity):
    """Thin infinite nonmagnetic tube; point dipole, low-speed resistive limit."""
    positive(radius, thickness, conductivity)
    if not isfinite(moment) or thickness > radius/10:
        raise ValueError('finite moment and thin wall required')
    return 45/1024*MU0**2*moment**2*conductivity*thickness/radius**4


def pipe_terminal(mass, drag, gravity=9.81):
    positive(mass, drag, gravity)
    return mass*gravity/drag


@dataclass(frozen=True)
class LoopResult:
    secondary: complex
    force_source: float
    force_receiver: float
    power_input: float
    power_heat: float


def loop_response(omega, current_peak, mutual, gradient, inductance, resistance):
    """Prescribed harmonic primary; passive RL secondary; fixed separation.

    gradient is dM/dz, z increasing away from receiver. Primary losses excluded.
    Peak phasors, exp(+i omega t); force pair within magnetoquasistatics.
    """
    positive(inductance, resistance)
    if not all(map(isfinite, (omega, current_peak, mutual, gradient))) or omega < 0:
        raise ValueError('invalid excitation')
    i2 = -1j*omega*mutual*current_peak/complex(resistance, omega*inductance)
    force = .5*gradient*(current_peak*i2.conjugate()).real
    power = .5*(1j*omega*mutual*i2*current_peak).real
    heat = .5*resistance*abs(i2)**2
    return LoopResult(i2, force, -force, power, heat)


def reflection_ratio(induction):
    """Fraction of ideal image force, p=4 h^2 omega mu0 sigma.

    Stable evaluation of -Re[(x-sqrt(x^2+i p))/(x+sqrt(x^2+i p))].
    Quad error is an estimate, not an interval certificate.
    """
    if not isfinite(induction) or not 0 <= induction <= 1e12:
        raise ValueError('induction parameter outside supported range')
    if induction == 0:
        return 0., 0.
    def integrand(x):
        q = csqrt(complex(x*x, induction))
        # Imaginary part of q computed without cancellation; -Re(r)>=0.
        a, b = q.real, q.imag
        response = 2*b*b/((x+a)**2+b*b)
        return x**3*exp(-x)*response/6
    # Split near the diffusion crossover to resolve weak induction.
    split = min(sqrt(induction), 20.)
    v1,e1 = quad(integrand, 0, split, epsabs=1e-30, epsrel=1e-9, limit=200)
    v2,e2 = quad(integrand, split, float('inf'), epsabs=1e-30, epsrel=1e-9, limit=200)
    return v1+v2, e1+e2


def halfspace(moment_peak, height, frequency, conductivity):
    """Vertical point dipole over homogeneous nonmagnetic conducting halfspace.

    Returns mean upward force, ideal image limit and estimated quad error (N).
    No radiation, finite coil, magnetic permeability contrast or power model.
    """
    positive(height, frequency, conductivity)
    if not isfinite(moment_peak):
        raise ValueError('finite dipole moment required')
    omega = 2*pi*frequency
    if omega*height/C > .01 or omega*EPS0/conductivity > .01:
        raise ValueError('outside magnetoquasistatic screening domain')
    ideal = 3*MU0*moment_peak**2/(64*pi*height**4)
    ratio, error = reflection_ratio(4*height**2*omega*MU0*conductivity)
    return ideal*ratio, ideal, ideal*error
