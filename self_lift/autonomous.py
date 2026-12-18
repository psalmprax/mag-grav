"""Conservative two-body toy model with two onboard dynamic coordinates.

Dimensionless Newtonian mechanics, hypothetical central interaction. Not a
material law, relativistic field theory, or demonstrated levitation device.
"""
from dataclasses import dataclass
import math
import numpy as np


@dataclass(frozen=True)
class Autonomous:
    n: int
    C: float
    k: float
    h: float
    b0: float
    earth_mass: float = 1000.0
    vehicle_mass: float = 1.0
    state_inertia: float = 1.0
    bias_inertia: float = 1.0

    def __post_init__(self):
        if type(self.n) is not int or not 1 <= self.n <= 16:
            raise ValueError('invalid exponent')
        vals = (self.C, self.k, self.h, self.b0, self.earth_mass,
                self.vehicle_mass, self.state_inertia, self.bias_inertia)
        if not all(math.isfinite(v) for v in vals) or self.C < 0 or min(
                self.k, self.h, self.earth_mass, self.vehicle_mass,
                self.state_inertia, self.bias_inertia) <= 0:
            raise ValueError('nonfinite parameter or nonpositive inertia/stiffness')

    @property
    def masses(self):
        M, m = self.earth_mass, self.vehicle_mass
        mu = 1/(1/M+1/m)
        return np.array([mu]*3+[self.state_inertia, self.bias_inertia])

    @staticmethod
    def coordinates(q):
        q = np.asarray(q, dtype=float)
        if q.shape != (5,) or not np.all(np.isfinite(q)):
            raise ValueError('expected five finite coordinates')
        r = float(np.linalg.norm(q[:3]))
        if not math.isfinite(r) or r < 1:
            raise ValueError('outside-planet domain only; impact not modeled')
        return q, r, q[3], q[4]

    def potential_gradient(self, q):
        q, r, s, b = self.coordinates(q)
        n, C, k, h = self.n, self.C, self.k, self.h
        f = C/r**n
        U = -1/r+f*s+k*(s-b)**2/2+h*(b-self.b0)**2/2
        d = 1/r**2-n*f*s/r
        return U, np.r_[d*q[:3]/r, f+k*(s-b), -k*(s-b)+h*(b-self.b0)]

    def relaxed(self, r):
        if not math.isfinite(r) or r < 1:
            raise ValueError('outside-planet domain only')
        f = self.C/r**self.n
        b = self.b0-f/self.h
        return b-f/self.k, b

    def reduced_potential(self, r):
        if not math.isfinite(r) or r < 1:
            raise ValueError('outside-planet domain only')
        f = self.C/r**self.n
        return -1/r+f*self.b0-f*f*(1/self.k+1/self.h)/2

    def hessian(self, q):
        q, r, s, b = self.coordinates(q)
        e = q[:3]/r
        f = self.C/r**self.n
        d = 1/r**2-self.n*f*s/r
        dd = -2/r**3+self.n*(self.n+1)*f*s/r**2
        H = np.zeros((5, 5))
        H[:3,:3] = dd*np.outer(e,e)+d/r*(np.eye(3)-np.outer(e,e))
        H[:3,3] = H[3,:3] = -self.n*f/r*e
        H[3:,3:] = [[self.k,-self.k],[-self.k,self.k+self.h]]
        return H

    def energy(self, q, v):
        v = np.asarray(v, dtype=float)
        if v.shape != (5,) or not np.all(np.isfinite(v)):
            raise ValueError('expected five finite velocities')
        return self.potential_gradient(q)[0]+float(np.dot(self.masses,v*v))/2

    def step(self, q, v, dt):
        if not math.isfinite(dt) or dt <= 0:
            raise ValueError('positive finite time step required')
        self.energy(q,v)
        q, v = np.asarray(q,dtype=float), np.asarray(v,dtype=float)
        half = v-dt*self.potential_gradient(q)[1]/(2*self.masses)
        q1 = q+dt*half
        v1 = half-dt*self.potential_gradient(q1)[1]/(2*self.masses)
        self.energy(q1,v1)
        return q1,v1

    def inertial_bodies(self, q, v, center, center_velocity):
        q, _, _, _ = self.coordinates(q)
        self.energy(q,v)
        center, center_velocity = map(lambda x: np.asarray(x,dtype=float),
                                       (center,center_velocity))
        if any(x.shape!=(3,) or not np.all(np.isfinite(x)) for x in (center,center_velocity)):
            raise ValueError('invalid center coordinates')
        M,m = self.earth_mass,self.vehicle_mass
        a,b = m/(M+m),M/(M+m)
        return (center-a*q[:3],center+b*q[:3],
                center_velocity-a*np.asarray(v)[:3],center_velocity+b*np.asarray(v)[:3])

    def barrier_margin(self, q, v, inner, outer):
        """Positive certifies confinement between both radii for exact dynamics."""
        _, r, _, _ = self.coordinates(q)
        if not 1 <= inner < r < outer or not math.isfinite(outer):
            raise ValueError('initial point must be strictly inside exterior shell')
        return min(self.reduced_potential(inner),self.reduced_potential(outer))-self.energy(q,v)


def inverse(n, radius, state, k, h, **kwargs):
    if type(n) is not int or not 1 <= n <= 16 or not all(
            math.isfinite(x) and x>0 for x in (radius,state,k,h)) or radius < 1:
        raise ValueError('invalid inverse target')
    C = radius**(n-1)/(n*state)
    f = C/radius**n
    return Autonomous(n,C,k,h,state+f*(1/k+1/h),**kwargs)
