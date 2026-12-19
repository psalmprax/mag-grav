"""Cross-check of max_sphere.py against NumPy and SciPy.

max_sphere.py is standard library only: its Bessel functions, quadrature rule
and searches are its own. Its tests therefore share those primitives. Here the
same statements are rebuilt from scipy.special, numpy's Gauss-Legendre rule and
scipy.optimize, so an error in a shared primitive cannot hide.

Two checks go beyond the module. The module expands to first order in the
vibration amplitude; these sum exact retarded fields for a shell moving by as
much as its own radius, which is what supports the figures quoted inside the
rigid limit: the magnetic field is v x E/c^2, and the field added by
acceleration does not depend on how far the shell has moved.
"""
import unittest

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import spherical_jn

from omega import max_sphere as m
from omega.priority_bounds import C, EPS0

R, SIGMA, V = 0.1, 2e-3, 50.0
MU0 = 1/(EPS0*C**2)


def exterior_constant(model, x):
    """C/(mu0 sigma V R^2), written out again from the boundary conditions."""
    if model == 'bound':
        return spherical_jn(0, x)+0j
    return np.exp(-1j*x)/(1-1j*x-x*x)


def closed_form_b(model, k, r, theta):
    x = k*R
    if r > R:
        slope = exterior_constant(model, x)*MU0*SIGMA*V*R**2*np.exp(1j*k*r)*(1j*k*r-1)/r**2
        return -slope*np.sin(theta)
    if model == 'conductor':
        return 0j
    return MU0*SIGMA*V*R*np.exp(1j*x)*k*spherical_jn(1, k*r)*np.sin(theta)


def quadrature_b(k, r, theta, radial, tangential, n=160):
    """B_phi from the retarded Biot-Savart law, vectorised over the whole shell."""
    u, w = np.polynomial.legendre.leggauss(n)
    a = 2*np.pi*np.arange(2*n)/(2*n)
    cosine, azimuth = np.meshgrid(u, a, indexing='ij')
    weight = np.outer(w, np.full(2*n, np.pi/n))
    sine = np.sqrt(1-cosine**2)
    r_hat = np.stack([sine*np.cos(azimuth), sine*np.sin(azimuth), cosine])
    theta_hat = np.stack([cosine*np.cos(azimuth), cosine*np.sin(azimuth), -sine])
    current = radial*cosine*r_hat+tangential*sine*theta_hat
    point = np.array([r*np.sin(theta), 0.0, r*np.cos(theta)])
    d = point[:, None, None]-R*r_hat
    distance = np.sqrt((d**2).sum(axis=0))
    kernel = (1/distance**2-1j*k/distance)*np.exp(1j*k*distance)/distance
    return MU0/(4*np.pi)*R**2*((current[2]*d[0]-current[0]*d[2])*kernel*weight).sum()


def moving_shell_field(radius, sigma, amplitude, omega, point, t, n=64):
    """Exact E and B of a shell with centre at amplitude cos(omega t) along z.

    The Lienard-Wiechert field of every surface element is summed at its own
    retarded time. Nothing is linearised, so the amplitude may be as large as
    the radius.
    """
    u, w = np.polynomial.legendre.leggauss(n)
    a = 2*np.pi*np.arange(2*n)/(2*n)
    cosine, azimuth = np.meshgrid(u, a, indexing='ij')
    charge = sigma*radius**2*np.outer(w, np.full(2*n, np.pi/n))
    sine = np.sqrt(1-cosine**2)
    rest = radius*np.stack([sine*np.cos(azimuth), sine*np.sin(azimuth), cosine])

    def separation(time):
        source = rest.copy()
        source[2] += amplitude*np.cos(omega*time)
        d = point[:, None, None]-source
        return d, np.sqrt((d**2).sum(axis=0))
    retarded = np.full(cosine.shape, t)
    for _ in range(8):                       # contracts by v/c each pass
        retarded = t-separation(retarded)[1]/C
    d, distance = separation(retarded)
    n_hat = d/distance
    beta, beta_dot = np.zeros_like(n_hat), np.zeros_like(n_hat)
    beta[2] = -amplitude*omega*np.sin(omega*retarded)/C
    beta_dot[2] = -amplitude*omega**2*np.cos(omega*retarded)/C
    kappa = 1-(n_hat*beta).sum(axis=0)
    velocity_part = (n_hat-beta)*(1-(beta**2).sum(axis=0))/(kappa**3*distance**2)
    radiation_part = np.cross(n_hat, np.cross(n_hat-beta, beta_dot, axis=0), axis=0)/(C*kappa**3*distance)
    e_each = charge/(4*np.pi*EPS0)*(velocity_part+radiation_part)
    return e_each.sum(axis=(1, 2)), (np.cross(n_hat, e_each, axis=0)/C).sum(axis=(1, 2))


def carried_static_field(radius, sigma, amplitude, omega, point, t):
    """Coulomb field of the shell where it is now, and v x E/c^2."""
    centre = np.array([0.0, 0.0, amplitude*np.cos(omega*t)])
    velocity = np.array([0.0, 0.0, -amplitude*omega*np.sin(omega*t)])
    d = point-centre
    e = sigma*radius**2/EPS0*d/np.linalg.norm(d)**3
    return e, np.cross(velocity, e)/C**2


class Reference(unittest.TestCase):
    def test_bessel_functions(self):
        for x in (1e-9, 1e-4, 9.9e-4, 1e-3, 0.03, 0.5, 0.999, 1.0, 1.3, 7.5, 40.0, 2e5):
            self.assertAlmostEqual(m.j0(x), spherical_jn(0, x), delta=1e-15)
            self.assertAlmostEqual(m.j1(x), spherical_jn(1, x), delta=1e-15*max(1, 1/x))
            self.assertAlmostEqual(m.j1_over(x)*x, spherical_jn(1, x), delta=1e-15)

    def test_gauss_legendre_rule(self):
        for n in (8, 24, 64):
            nodes, weights = m.gauss_legendre(n)
            u, w = np.polynomial.legendre.leggauss(n)
            self.assertLess(np.max(np.abs(np.sort(nodes)-u)), 1e-14)
            self.assertLess(np.max(np.abs(np.array(weights)[np.argsort(nodes)]-w)), 1e-14)

    def test_fields_of_both_surface_currents(self):
        unit = MU0*SIGMA*V
        for model in m.MODELS:
            for x in (0.3, 0.8556, 3.0, 7.5):
                k = x/R
                slope = exterior_constant(model, x)*MU0*SIGMA*V*R**2*np.exp(1j*x)*(1j*x-1)/R**2
                tangential = -SIGMA*V if model == 'bound' else slope/MU0
                # The module reports the same surface current.
                self.assertAlmostEqual(abs(m.surface_current(R, SIGMA, V, k, model)[1]-tangential)
                                       / (SIGMA*V), 0, places=13)
                for r, theta in ((0.3*R, 0.9), (0.7*R, 2.2), (1.5*R, 0.7), (4.0*R, 1.9)):
                    direct = quadrature_b(k, r, theta, SIGMA*V, tangential)
                    self.assertLess(abs(direct-closed_form_b(model, k, r, theta))/unit, 1e-12)
                    module = m.vibration_fields(R, SIGMA, V, k, r, theta, None, model)[2]
                    self.assertLess(abs(direct-module)/unit, 1e-12)

    def test_conductor_boundary_condition_from_the_formula(self):
        for x in (0.3, 0.8556, 3.0, 7.5):
            k = x/R
            constant = exterior_constant('conductor', x)*MU0*SIGMA*V*R**2
            e_theta = 1j*C/k*constant*np.exp(1j*x)*(1-1j*x-x*x)/R**3
            target = SIGMA*(1j*V/(k*C))/(EPS0*R)
            self.assertLess(abs(e_theta-target)/abs(target), 1e-12)
            module = m.vibration_fields(R, SIGMA, V, k, R, np.pi/2, 'out', 'conductor')[1]
            self.assertLess(abs(module-e_theta)/abs(e_theta), 1e-12)

    def test_surface_gain_maxima(self):
        gains = {'bound': lambda x: np.abs(spherical_jn(0, x))*np.sqrt(1+x*x),
                 'conductor': lambda x: np.sqrt((1+x*x)/(1-x*x+x**4))}
        for model, gain in gains.items():
            best = minimize_scalar(lambda x: -gain(x), bounds=(0.2, 2.5), method='bounded',
                                   options={'xatol': 1e-12})
            value, where = m.surface_gain_maximum(model)
            self.assertAlmostEqual(value, -best.fun, places=13)
            # A search on a flat maximum fixes its position to about eight digits;
            # the root of the slope fixes it properly.
            self.assertAlmostEqual(where, best.x, places=6)
            root = brentq(lambda x: (gain(x+1e-6)-gain(x-1e-6))/2e-6, where-0.05, where+0.05, xtol=1e-14)
            self.assertAlmostEqual(where, root, places=9)
            # No larger value anywhere out to kR = 200.
            self.assertLessEqual(np.max(gain(np.linspace(1e-3, 200, 400001))), value*(1+1e-12))

    def test_interior_flux_coefficient(self):
        def profile(y):
            return np.abs(spherical_jn(1, y))*np.abs(spherical_jn(0, y)-spherical_jn(1, y)/y)/2
        best = minimize_scalar(lambda y: -profile(y), bounds=(0.5, 2.0), method='bounded',
                               options={'xatol': 1e-12})
        self.assertAlmostEqual(m.interior_flux_coefficient(50.0), -best.fun, places=13)
        self.assertLessEqual(np.max(profile(np.linspace(1e-3, 300, 300001))), -best.fun*(1+1e-12))

    def test_slow_motion_carries_the_static_field_at_any_amplitude(self):
        # The rigid-limit figures rest on this, not on the expansion in amplitude:
        # a shell moving slowly has B = v x E/c^2 with E its Coulomb field where
        # it is now, and the departure is second order in kR whatever the amplitude.
        def departure(amplitude, x):
            omega, worst_b, worst_e = x*C/R, 0.0, 0.0
            for point in (np.array([2.5*R, 0.0, 0.4*R]), np.array([0.0, 3.0*R, -0.5*R])):
                times = [2*np.pi*j/(24*omega) for j in range(24)]
                peak = max(np.linalg.norm(carried_static_field(R, SIGMA, amplitude*R, omega, point, t)[1])
                           for t in times)
                for t in times:
                    e, b = moving_shell_field(R, SIGMA, amplitude*R, omega, point, t)
                    e0, b0 = carried_static_field(R, SIGMA, amplitude*R, omega, point, t)
                    worst_b = max(worst_b, np.linalg.norm(b-b0)/peak)
                    worst_e = max(worst_e, np.linalg.norm(e-e0)/np.linalg.norm(e0))
            return worst_b, worst_e
        for amplitude in (0.3, 1.0):
            coarse, fine = departure(amplitude, 2e-3), departure(amplitude, 2e-4)
            for (b, e), x in ((coarse, 2e-3), (fine, 2e-4)):
                self.assertLess(b, 6*x*x, (amplitude, x))
                self.assertLess(e, 3*x*x, (amplitude, x))
            self.assertAlmostEqual(coarse[0]/fine[0], 100, delta=2)
            self.assertAlmostEqual(coarse[1]/fine[1], 100, delta=2)
        # The comparison is not vacuous: at kR = 0.3 the two fields differ visibly.
        self.assertGreater(departure(0.3, 0.3)[0], 0.05)

    def test_acceleration_field_is_the_same_at_any_amplitude(self):
        # A shell at its turning point is at rest and accelerating. Its exact
        # retarded field, less its Coulomb field, is the acceleration field of
        # the module to second order in kR, whether it has moved by a hundredth
        # of its radius or by the whole of it. The conductor differs from bound
        # charge only by the charge this field induces, so this is what carries
        # the rigid-limit figures over to the conductor.
        def unit(theta, azimuth):
            return (np.array([np.sin(theta)*np.cos(azimuth), np.sin(theta)*np.sin(azimuth), np.cos(theta)]),
                    np.array([np.cos(theta)*np.cos(azimuth), np.cos(theta)*np.sin(azimuth), -np.sin(theta)]))

        def departure(amplitude, x):
            omega, worst = x*C/R, 0.0
            for r, theta, azimuth in ((1.5*R, 0.6, 0.0), (2.5*R, 1.9, 1.1), (4.0*R, 2.8, 2.0)):
                r_hat, theta_hat = unit(theta, azimuth)
                point = r*r_hat+np.array([0.0, 0.0, amplitude*R])
                exact = moving_shell_field(R, SIGMA, amplitude*R, omega, point, 0.0)[0]
                coulomb = carried_static_field(R, SIGMA, amplitude*R, omega, point, 0.0)[0]
                e_r, e_theta = m.acceleration_field(R, SIGMA, -amplitude*R*omega**2, r, theta)
                predicted = e_r*r_hat+e_theta*theta_hat
                worst = max(worst, np.linalg.norm(exact-coulomb-predicted)/np.linalg.norm(predicted))
            return worst
        for amplitude in (0.01, 0.3, 1.0):
            coarse, fine = departure(amplitude, 2e-2), departure(amplitude, 2e-3)
            self.assertLess(coarse, 4e-3, amplitude)
            self.assertLess(fine, 4e-5, amplitude)
            self.assertAlmostEqual(coarse/fine, 100, delta=3)

    def test_radiated_power_from_a_far_field_integral(self):
        u, w = np.polynomial.legendre.leggauss(16)
        for model in m.MODELS:
            for x in (0.05, 0.8556, 3.0, 12.0):
                k, r = x/R, 400*R
                constant = exterior_constant(model, x)*MU0*SIGMA*V*R**2
                wave = np.exp(1j*k*r)
                slope = constant*wave*(1j*k*r-1)/r**2
                curve = constant*wave*(2-2j*k*r-(k*r)**2)/r**3
                sine = np.sqrt(1-u**2)
                e_theta, b_phi = 1j*C/k*(curve+slope/r)*sine, -slope*sine
                power = 2*np.pi*r*r*np.sum(w*np.real(e_theta*np.conj(b_phi))/(2*MU0))
                self.assertAlmostEqual(power/m.radiated_power(R, SIGMA, V, k, model), 1, places=11)


if __name__ == '__main__':
    unittest.main()
