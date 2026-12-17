"""Passive coupled-circuit force optimisation at fixed geometry (SI, peak phasors)."""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import eigh


def real_array(x, shape):
    a = np.asarray(x)
    if np.iscomplexobj(a) or a.shape != shape:
        raise ValueError('real array with expected shape required')
    a = np.array(a, dtype=float)
    if not np.isfinite(a).all():
        raise ValueError('nonfinite parameter')
    return a


def symmetric(x, n, positive=False):
    a = real_array(x, (n, n))
    if not np.array_equal(a, a.T):
        raise ValueError('symmetric matrix required')
    if positive:
        np.linalg.cholesky(a)
    return a


@dataclass(frozen=True)
class Response:
    secondary: np.ndarray
    voltage: np.ndarray
    force: float
    reaction: float
    primary_heat: float
    secondary_heat: float
    input_power: float
    reactive_power: float


class ArrayModel:
    def __init__(self, omega, lp, ls, mutual, gradient, rp, rs, inverse_c=None):
        if not np.isfinite(omega) or omega <= 0:
            raise ValueError('positive finite angular frequency required')
        shape = np.shape(mutual)
        if len(shape) != 2 or not all(1 <= n <= 32 for n in shape):
            raise ValueError('1..32 primary and secondary circuits required')
        p, s = shape
        m, g = real_array(mutual, shape), real_array(gradient, shape)
        lp, ls = symmetric(lp, p), symmetric(ls, s)
        rp, rs = symmetric(rp, p, True), symmetric(rs, s, True)
        np.linalg.cholesky(np.block([[lp, m], [m.T, ls]]))
        k = np.zeros((s,s)) if inverse_c is None else symmetric(inverse_c, s)
        if np.linalg.eigvalsh(k)[0] < 0:
            raise ValueError('passive inverse capacitance required')
        z = rs + 1j*(omega*ls-k/omega)
        if np.linalg.cond(z) > 1e10:
            raise ValueError('ill-conditioned secondary impedance')
        t = np.linalg.solve(z, -1j*omega*m.T)
        f = g@t
        self.F = (f+f.conj().T)/4
        self.P = (rp+t.conj().T@rs@t)/2
        self.Z = rp+1j*omega*(lp+m@t)
        self.T, self.rp, self.rs = t, rp, rs
        self.p = p
        for a in (self.F,self.P,self.Z,self.T,self.rp,self.rs):
            if not np.isfinite(a).all():
                raise ValueError('nonfinite response matrix')
            a.setflags(write=False)
        if np.linalg.cond(self.P) > 1e10:
            raise ValueError('ill-conditioned power metric')

    def evaluate(self, current):
        i = np.asarray(current, dtype=complex)
        if i.shape != (self.p,) or not np.isfinite(i).all():
            raise ValueError('invalid peak current vector')
        j, v = self.T@i, self.Z@i
        force = float(np.vdot(i,self.F@i).real)
        p = float(np.vdot(i,self.rp@i).real/2)
        s = float(np.vdot(j,self.rs@j).real/2)
        power = np.vdot(i,v)/2
        if not np.isfinite([force,p,s,power.real,power.imag]).all():
            raise ValueError('nonfinite result')
        if abs(power.real-p-s) > 1e-8*max(p+s,1e-30):
            raise ArithmeticError('input/heat balance failure')
        return Response(j,v,force,-force,p,s,float(power.real),float(power.imag))

    def optimum(self, watts, in_phase=False):
        """Maximum signed force at fixed real power, no voltage/current/mass caps."""
        if not np.isfinite(watts) or watts <= 0:
            raise ValueError('positive finite power required')
        f,p = (self.F.real,self.P.real) if in_phase else (self.F,self.P)
        values, vectors = eigh(f,p)
        i = vectors[:,-1]*np.sqrt(watts)
        r = self.evaluate(i)
        if not np.isclose(r.input_power,watts,rtol=1e-8,atol=0):
            raise ArithmeticError('power normalization failure')
        residual = np.linalg.norm(f@vectors[:,-1]-values[-1]*p@vectors[:,-1])
        return i,r,float(values[-1]),float(residual)


def example(omega=1000., tuned=False):
    """Synthetic reciprocal circuit; not a calibrated coil or natural medium."""
    return ArrayModel(omega, [[.02,.002],[.002,.02]], [[.01,.001],[.001,.012]],
                      [[.001,.0004],[.0002,.0012]],
                      [[-.003,-.001],[-.0005,-.004]],
                      [[.2,0],[0,.3]], [[.5,0],[0,.6]],
                      [[9000,0],[0,11000]] if tuned else None)
