"""Checks of the charged-sphere solution in max_sphere.py.

Every closed form is tested against something that does not share its
derivation: quadrature over the sources, a field equation that was not used to
build the field, or an energy or momentum balance. test_max_sphere_reference.py
repeats the central ones with NumPy and SciPy.
"""
import cmath
import json
import unittest
from math import isfinite, pi, sin, cos, sqrt

from omega import max_sphere as m
from omega.priority_bounds import C, EPS0

R, SIGMA, V, SPIN = 0.1, 2e-3, 50.0, 3e3
# The Poynting balance includes the Coulomb field, larger than the first-order
# field by c kR/V; a faster vibration keeps its roundoff out of the comparison.
FAST = 3e3
INSIDE = [(0.02*R, 0.3), (0.5*R, 0.4), (0.8*R, 1.2), (0.9*R, 2.6)]
OUTSIDE = [(1.2*R, 0.5), (1.5*R, 0.7), (3.0*R, 2.1), (20*R, 1.0)]
FREQUENCIES = (0.05, 1.3, 7.5, 12.0)


class Quadrature(unittest.TestCase):
    def test_gauss_legendre_is_exact_on_polynomials(self):
        for n in (1, 2, 5, 24):
            nodes, weights = m.gauss_legendre(n)
            self.assertAlmostEqual(sum(weights), 2, places=13)
            degree = 2*n-2
            self.assertAlmostEqual(sum(w*x**degree for x, w in zip(nodes, weights)),
                                   2/(degree+1), places=13)
        for bad in (0, -1, 2.0, True):
            with self.assertRaises(ValueError):
                m.gauss_legendre(bad)

    def test_spherical_bessel_series_join_the_closed_forms(self):
        for x in (1e-3-1e-9, 1e-3+1e-9, 1e-2-1e-9, 1e-2+1e-9, 0.3, 2.0):
            self.assertAlmostEqual(m.j0(x), sin(x)/x, places=14)
            self.assertAlmostEqual(m.j1(x), sin(x)/x**2-cos(x)/x, places=12)
        self.assertAlmostEqual(m.j1_over(0.0), 1/3, places=15)


class Rotation(unittest.TestCase):
    def test_interior_field_is_uniform_two_thirds(self):
        # Acceptance (1) of the MAX specification: (2/3) mu0 sigma R omega to 1e-9,
        # here against Biot-Savart quadrature of the surface current.
        uniform = 2*m.MU0*SIGMA*R*SPIN/3
        for r, theta in INSIDE:
            b_r, b_theta = m.rotation_field_quadrature(R, SIGMA, SPIN, r, theta, 160)
            self.assertAlmostEqual((b_r*cos(theta)-b_theta*sin(theta))/uniform, 1, delta=1e-9)
            self.assertAlmostEqual((b_r*sin(theta)+b_theta*cos(theta))/uniform, 0, delta=1e-9)
            for exact, quad in zip(m.rotation_field(R, SIGMA, SPIN, r, theta), (b_r, b_theta)):
                self.assertAlmostEqual(quad/uniform, exact/uniform, delta=1e-9)

    def test_exterior_field_is_a_dipole(self):
        moment = 4*pi*SIGMA*SPIN*R**4/3
        for r, theta in OUTSIDE:
            scale = m.MU0*moment/(4*pi*r**3)
            exact = m.rotation_field(R, SIGMA, SPIN, r, theta)
            self.assertAlmostEqual(exact[0]/scale, 2*cos(theta), places=13)
            self.assertAlmostEqual(exact[1]/scale, sin(theta), places=13)
            for a, b in zip(exact, m.rotation_field_quadrature(R, SIGMA, SPIN, r, theta, 160)):
                self.assertAlmostEqual(b/scale, a/scale, delta=1e-9)

    def test_tangential_jump_is_the_surface_current(self):
        for theta in (0.3, 1.1, pi/2, 2.4):
            inside = m.rotation_field(R, SIGMA, SPIN, R*(1-1e-12), theta)
            outside = m.rotation_field(R, SIGMA, SPIN, R*(1+1e-12), theta)
            self.assertAlmostEqual((outside[1]-inside[1])/(m.MU0*SIGMA*SPIN*R*sin(theta)), 1, places=9)
            self.assertAlmostEqual((outside[0]-inside[0])/(m.MU0*SIGMA*SPIN*R), 0, places=9)

    def test_quadrature_refuses_points_on_the_shell(self):
        with self.assertRaises(ValueError):
            m.rotation_field_quadrature(R, SIGMA, SPIN, 1.01*R, 1.0)


class Vibration(unittest.TestCase):
    def test_potential_matches_the_retarded_integral(self):
        for x in FREQUENCIES:
            for r, _ in INSIDE[1:]+OUTSIDE:
                exact = m.vibration_potential(R, SIGMA, V, x/R, r)[0]
                direct = m.vibration_potential_quadrature(R, SIGMA, V, x/R, r)
                self.assertLess(abs(exact-direct)/abs(exact), 1e-10, (x, r))

    def test_potential_is_continuous_with_the_right_kink(self):
        for x in FREQUENCIES:
            k = x/R
            f_in, df_in, _ = m.vibration_potential(R, SIGMA, V, k, R, 'in')
            f_out, df_out, _ = m.vibration_potential(R, SIGMA, V, k, R, 'out')
            self.assertLess(abs(f_out-f_in)/abs(f_in), 1e-13)
            # The shell current makes f' jump by -mu0 sigma V.
            self.assertLess(abs((df_out-df_in)/(m.MU0*SIGMA*V)+1), 1e-12)

    def test_derivatives_agree_with_finite_differences(self):
        for x in (0.05, 1.3, 7.5):
            k = x/R
            for r in (0.4*R, 2.0*R):
                h = 1e-3*r
                _, df, d2f = m.vibration_potential(R, SIGMA, V, k, r)
                first = m._derivative(lambda rr: m.vibration_potential(R, SIGMA, V, k, rr)[0], r, h)
                second = m._derivative(lambda rr: m.vibration_potential(R, SIGMA, V, k, rr)[1], r, h)
                # Seven-point stencil: truncation (h k)^6/140 is negligible here.
                # The tolerance covers roundoff, amplified by 1/h.
                self.assertLess(abs(first-df)/abs(df), 1e-7)
                self.assertLess(abs(second-d2f)/abs(d2f), 1e-7)

    def test_faraday_law_holds(self):
        for x in FREQUENCIES:
            for r, theta in INSIDE[1:]+OUTSIDE:
                self.assertLess(m.faraday_residual(R, SIGMA, V, x/R, r, theta), 1e-8, (x, r))
        with self.assertRaises(ValueError):
            m.faraday_residual(R, SIGMA, V, 1.3/R, 1.001*R, 1.0)

    def test_field_jumps_are_those_of_the_displaced_charge(self):
        # Shifting the shell by a = iV/Omega shifts its Coulomb field: outside
        # the regular part gains 2 sigma a cos(theta)/(eps0 R), and the dipole
        # layer makes the tangential field jump by sigma a sin(theta)/(eps0 R).
        for x in FREQUENCIES:
            k = x/R
            displacement = 1j*V/(k*C)
            for theta in (0.4, 1.3, 2.5):
                inside = m.vibration_fields(R, SIGMA, V, k, R, theta, 'in')
                outside = m.vibration_fields(R, SIGMA, V, k, R, theta, 'out')
                unit = SIGMA*displacement/(EPS0*R)
                self.assertLess(abs((outside[0]-inside[0])/(2*unit*cos(theta))-1), 1e-12)
                self.assertLess(abs((outside[1]-inside[1])/(unit*sin(theta))-1), 1e-12)
                self.assertLess(abs((outside[2]-inside[2])/(m.MU0*SIGMA*V*sin(theta))-1), 1e-12)

    def test_centre_field_is_uniform_along_the_axis(self):
        k = 4.0/R
        amplitude = m.MU0*SIGMA*V*R*cmath.exp(1j*k*R)
        expected = 2j*k*C*amplitude/3
        for theta in (0.2, 1.0, 2.9):
            e_r, e_theta, b_phi = m.vibration_fields(R, SIGMA, V, k, 1e-9*R, theta)
            self.assertLess(abs(e_r*cos(theta)-e_theta*sin(theta)-expected)/abs(expected), 1e-12)
            self.assertLess(abs(e_r*sin(theta)+e_theta*cos(theta))/abs(expected), 1e-12)
            self.assertLess(abs(b_phi)*C/abs(expected), 1e-8)

    def test_the_shell_side_must_be_stated(self):
        with self.assertRaises(ValueError):
            m.vibration_fields(R, SIGMA, V, 1.3/R, R, 1.0)
        with self.assertRaises(ValueError):
            m.vibration_fields(R, SIGMA, V, 1.3/R, R, 1.0, 'surface')


class Power(unittest.TestCase):
    def test_flux_is_the_same_through_every_exterior_sphere(self):
        for x in FREQUENCIES:
            power = m.radiated_power(R, SIGMA, V, x/R)
            for r in (1.0001*R, 1.5*R, 5*R, 500*R):
                self.assertAlmostEqual(m.flux_through_sphere(R, SIGMA, V, x/R, r)/power, 1, places=11)

    def test_no_net_power_crosses_an_interior_sphere(self):
        for x in FREQUENCIES:
            power = m.radiated_power(R, SIGMA, V, x/R)
            for r in (0.1*R, 0.6*R, 0.999*R):
                self.assertLess(abs(m.flux_through_sphere(R, SIGMA, V, x/R, r))/power, 1e-11)

    def test_small_sphere_radiates_the_larmor_power(self):
        # Acceptance (2): the long-wavelength limit.
        for x in (1e-4, 1e-3, 1e-2):
            ratio = m.radiated_power(R, SIGMA, V, x/R)/m.larmor_power(R, SIGMA, V, x/R)
            self.assertAlmostEqual(ratio, 1-x*x/3, delta=x**4)

    def test_shell_does_not_radiate_at_multiples_of_pi(self):
        for n in (1, 2, 5):
            k = n*pi/R
            self.assertLess(m.radiated_power(R, SIGMA, V, k)/m.larmor_power(R, SIGMA, V, k), 1e-28)
            self.assertLess(abs(m.self_force(R, SIGMA, V, k))
                            / abs(m.self_force(R, SIGMA, V, (n+0.5)*pi/R)), 1e-14)

    def test_self_force_from_the_fields_is_sommerfeld_page(self):
        for x in FREQUENCIES+(pi/2, 30.0):
            exact = m.self_force(R, SIGMA, V, x/R)
            self.assertLess(abs(m.self_force_from_fields(R, SIGMA, V, x/R)-exact)/abs(exact), 1e-12)

    def test_mechanical_power_equals_radiated_power(self):
        # Acceptance (3), cycle-averaged and including the source: the work done
        # against the self-force is the power crossing any exterior sphere.
        for x in FREQUENCIES+(pi/2,):
            k = x/R
            mechanical = -0.5*(m.self_force(R, SIGMA, V, k)*V).real
            self.assertAlmostEqual(mechanical/m.radiated_power(R, SIGMA, V, k), 1, places=12)
            self.assertAlmostEqual(mechanical/m.flux_through_sphere(R, SIGMA, V, k, 3*R), 1, places=11)

    def test_low_frequency_self_force_is_mass_plus_radiation_reaction(self):
        x = 1e-3
        k = x/R
        force = m.self_force(R, SIGMA, V, k)
        charge = 4*pi*R**2*SIGMA
        # F = -m dv/dt + Q^2/(6 pi eps0 c^3) d2v/dt2, with m = (4/3) U/c^2.
        self.assertAlmostEqual(force.imag/(k*C*V*m.electromagnetic_mass(R, SIGMA)), 1, delta=x*x)
        self.assertAlmostEqual(force.real/(-charge**2*k*k*V/(6*pi*EPS0*C)), 1, delta=x*x)
        energy = charge**2/(8*pi*EPS0*R)
        self.assertAlmostEqual(m.electromagnetic_mass(R, SIGMA)/(4*energy/(3*C**2)), 1, places=14)


class PoyntingTheorem(unittest.TestCase):
    def test_balance_closes_in_source_free_shells(self):
        # Acceptance (3), instantaneous: stored-energy rate plus net outflow
        # vanishes, with rotation and the Coulomb field included.
        for x in (0.3, 1.3, 7.5):
            for inner, outer in ((1.1*R, 2.5*R), (0.2*R, 0.9*R)):
                for phase in (0.0, 0.7, 1.9, 3.3, 5.5):
                    parts = m.poynting_balance(R, SIGMA, SPIN, FAST, x/R, inner, outer, phase, 48)
                    self.assertLess(abs(parts['residual']), 1e-9, (x, inner, phase))

    def test_balance_is_not_trivially_zero(self):
        parts = m.poynting_balance(R, SIGMA, SPIN, FAST, 1.3/R, 1.1*R, 2.5*R, 0.7)
        scale = max(abs(parts['storage']), abs(parts['flux_out']), abs(parts['flux_in']))
        self.assertGreater(abs(parts['storage']), 0.1*scale)
        self.assertGreater(abs(parts['flux_out']-parts['flux_in']), 0.1*scale)
        # Dropping the stored-energy term leaves an imbalance of order one.
        self.assertGreater(abs(parts['flux_out']-parts['flux_in'])/scale, 1e6*abs(parts['residual']))

    def test_refinement_does_not_move_the_result(self):
        # Acceptance (3) asks for closure under mesh halving.
        coarse, fine, finer = (m.poynting_balance(R, SIGMA, SPIN, FAST, 1.3/R, 1.1*R, 2.5*R, 1.9, n)
                               for n in (6, 12, 24))
        self.assertLess(abs(fine['residual']), abs(coarse['residual']))
        self.assertLess(abs(coarse['residual']), 1e-6)
        self.assertLess(abs(fine['residual']), 1e-9)
        self.assertLess(abs(finer['residual']), 1e-9)
        self.assertAlmostEqual(fine['storage']/finer['storage'], 1, places=9)

    def test_static_fields_carry_no_radial_flux(self):
        still = m.total_fields(R, SIGMA, SPIN, 0.0, 1.3/R, 1.4*R, 1.1, 0.0)[0]
        s_r, s_theta, s_phi = m.poynting(still)
        self.assertEqual(s_r, 0.0)
        self.assertEqual(s_theta, 0.0)
        self.assertGreater(abs(s_phi), 0)

    def test_balance_is_refused_across_the_charged_shell(self):
        for inner, outer in ((0.5*R, 1.5*R), (1.5*R, 1.2*R), (0.5*R, R)):
            with self.assertRaises(ValueError):
                m.poynting_balance(R, SIGMA, SPIN, V, 1.3/R, inner, outer, 0.0)


class SourceBalance(unittest.TestCase):
    TERMS = ('coulomb', 'cross', 'storage', 'flux', 'mechanical')

    def test_balance_closes_at_every_instant_with_the_body_inside(self):
        # Acceptance (3) in full: the rate of change of field energy in a ball
        # that contains the moving body, plus the flux out of it, is the power
        # fed by whatever moves the body. Every instant, both bodies.
        for model in m.MODELS:
            for x in (0.3, 1.3, 3.0, 7.5):
                for outer in (1.2*R, 2.5*R):
                    for j in range(8):
                        parts = m.energy_balance_with_source(R, SIGMA, V, x/R, outer, 0.1+2*pi*j/8, 48, model)
                        self.assertLess(abs(parts['residual']), 1e-11, (model, x, outer, j))

    def test_every_term_is_needed(self):
        # The balance is not carried by one or two terms: each of the five
        # reaches at least 30% of the largest at some phase.
        for model in m.MODELS:
            largest = dict.fromkeys(self.TERMS, 0.0)
            for j in range(24):
                parts = m.energy_balance_with_source(R, SIGMA, V, 1.3/R, 1.2*R, 0.1+2*pi*j/24, 48, model)
                scale = max(abs(parts[key]) for key in self.TERMS)
                for key in self.TERMS:
                    largest[key] = max(largest[key], abs(parts[key])/scale)
            for key in self.TERMS:
                self.assertGreater(largest[key], 0.3, (model, key))

    def test_cycle_average_is_the_radiated_power(self):
        for model in m.MODELS:
            rows = [m.energy_balance_with_source(R, SIGMA, V, 1.3/R, 2.5*R, 2*pi*j/24, 48, model)
                    for j in range(24)]
            power = m.radiated_power(R, SIGMA, V, 1.3/R, model)
            mean = {key: sum(row[key] for row in rows)/24 for key in self.TERMS}
            self.assertAlmostEqual(mean['flux']/power, 1, places=12)
            self.assertAlmostEqual(mean['mechanical']/power, 1, places=12)
            self.assertLess(abs(mean['coulomb']+mean['cross']+mean['storage'])/power, 1e-12)

    def test_quadrature_refinement_converges(self):
        for model in m.MODELS:
            residuals = [abs(m.energy_balance_with_source(R, SIGMA, V, 1.3/R, 2.5*R, 0.7, n, model)['residual'])
                         for n in (4, 6, 8, 12)]
            self.assertEqual(residuals, sorted(residuals, reverse=True))
            self.assertGreater(residuals[0], 1e-6)
            self.assertLess(residuals[-1], 1e-11)

    def test_slow_motion_stores_the_kinetic_energy_of_the_electromagnetic_mass(self):
        # At low frequency the power fed in is d/dt of m v^2/2 with m = (4/3) U/c^2.
        x, phase = 1e-3, 0.6
        k = x/R
        mass = m.electromagnetic_mass(R, SIGMA)
        velocity, acceleration = V*cos(phase), -k*C*V*sin(phase)
        for model in m.MODELS:
            parts = m.energy_balance_with_source(R, SIGMA, V, k, 50*R, phase, 48, model)
            self.assertAlmostEqual(parts['mechanical']/(mass*velocity*acceleration), 1, delta=1e-2)

    def test_carried_dipole_is_the_static_limit_of_the_field(self):
        for model in m.MODELS:
            for r, theta in ((1.2*R, 0.5), (3.0*R, 2.1)):
                e_r, e_theta, _ = m.vibration_fields(R, SIGMA, V, 1e-4/R, r, theta, 'out', model)
                d_r, d_theta = m.carried_dipole(R, SIGMA, V, 1e-4/R, r, theta)
                self.assertLess(abs(e_r-d_r)/abs(d_r), 1e-6)
                self.assertLess(abs(e_theta-d_theta)/abs(d_theta), 1e-6)

    def test_refused_inputs(self):
        for call in (lambda: m.energy_balance_with_source(R, SIGMA, V, 1.3/R, R, 0.0),
                     lambda: m.energy_balance_with_source(R, SIGMA, V, 1.3/R, 0.5*R, 0.0),
                     lambda: m.energy_balance_with_source(R, SIGMA, V, 1.3/R, 2*R, 0.0, 48, 'dielectric'),
                     lambda: m.energy_balance_with_source(R, SIGMA, V, 0.0, 2*R, 0.0)):
            with self.assertRaises(ValueError):
                call()


class SlowMotion(unittest.TestCase):
    def test_acceleration_field_is_the_slow_limit_of_the_regular_field(self):
        # The full bound-charge field, less the carried dipole, tends to the
        # acceleration field. The departure is first order in kR.
        departures = []
        for x in (1e-3, 1e-2, 3e-2):
            k, worst = x/R, 0.0
            amplitude = -1j*k*C*V                          # acceleration amplitude
            for r, theta, side in ((0.5*R, 0.7, 'in'), (0.9*R, 2.0, 'in'), (1.2*R, 0.5, 'out'),
                                   (3.0*R, 1.9, 'out')):
                e_r, e_theta, _ = m.vibration_fields(R, SIGMA, V, k, r, theta, side)
                if side == 'out':
                    d_r, d_theta = m.carried_dipole(R, SIGMA, V, k, r, theta)
                    e_r, e_theta = e_r-d_r, e_theta-d_theta
                u_r, u_theta = m.acceleration_field(R, SIGMA, 1.0, r, theta)
                worst = max(worst, abs(e_r-amplitude*u_r)/abs(amplitude*u_r),
                            abs(e_theta-amplitude*u_theta)/abs(amplitude*u_theta))
            self.assertLess(worst, 5*x)
            departures.append(worst)
        self.assertAlmostEqual(departures[1]/departures[0], 10, delta=0.5)

    def test_acceleration_field_inside_is_the_self_force_per_charge(self):
        charge = 4*pi*R**2*SIGMA
        acceleration = 7.0
        for r, theta in INSIDE:
            e_r, e_theta = m.acceleration_field(R, SIGMA, acceleration, r, theta)
            along = e_r*cos(theta)-e_theta*sin(theta)
            self.assertAlmostEqual(along*charge/(-m.electromagnetic_mass(R, SIGMA)*acceleration), 1, places=13)
            self.assertAlmostEqual((e_r*sin(theta)+e_theta*cos(theta))/along, 0, places=13)
        # The component along the surface is continuous across it.
        for theta in (0.4, 1.3, 2.5):
            inside = m.acceleration_field(R, SIGMA, acceleration, R*(1-1e-12), theta)[1]
            outside = m.acceleration_field(R, SIGMA, acceleration, R*(1+1e-12), theta)[1]
            self.assertAlmostEqual(outside/inside, 1, places=10)

    def test_charge_induced_on_the_conductor(self):
        # Slow limit: -2 sigma a R/c^2, from electrostatics alone.
        acceleration = 3.0
        self.assertAlmostEqual(m.induced_charge_from_acceleration(R, SIGMA, acceleration)
                               / (-2*SIGMA*acceleration*R/C**2), 1, places=13)
        # Full solution: the closed form, which tends to that limit.
        for x in (1e-2, 5e-2, 0.5, 1.3, 7.5):
            full = m.induced_charge(R, SIGMA, V, x/R)
            closed = 2j*SIGMA*(V/C)*x/(1-1j*x-x*x)
            self.assertLess(abs(full/closed-1), 1e-13/(x*x)+1e-13)
            slow = m.induced_charge_from_acceleration(R, SIGMA, 1.0)*(-1j*x/R*C*V)
            self.assertLess(abs(full/slow-1/(1-1j*x-x*x)), 1e-13/(x*x)+1e-13)
        self.assertLess(abs(m.induced_charge(R, SIGMA, V, 1e-2/R)
                            / (m.induced_charge_from_acceleration(R, SIGMA, 1.0)*(-1j*1e-2/R*C*V))-1), 2e-2)


class PeakFlux(unittest.TestCase):
    def test_surface_gain_exceeds_one(self):
        gain, where = m.surface_gain_maximum()
        self.assertAlmostEqual(gain, 1.2157293, places=7)
        # Position from a 40-digit root of the derivative of the gain: 1.28554397529583.
        self.assertAlmostEqual(where, 1.28554397529583, places=13)
        self.assertAlmostEqual(m.surface_gain(1e-6), 1, places=11)
        self.assertGreater(m.surface_gain(1.0), 1)
        self.assertLessEqual(max(m.surface_gain(i/50) for i in range(1, 5000)), gain*(1+1e-12))
        # At high frequency it is |sin(kR)|, never the full mu0 K on resonance nodes.
        self.assertAlmostEqual(m.surface_gain(200.0), abs(sin(200.0)), places=4)
        with self.assertRaises(ValueError):
            m.surface_gain(0)

    def test_exterior_flux_is_largest_at_the_surface(self):
        # The Coulomb field falls as 1/r^2 and the tangential field no slower
        # than 1/r, so the leading flux falls away from the body at every kR.
        for model in m.MODELS:
            for x in (0.05, 0.86, 1.29, 7.5, 40.0):
                def peak(r):
                    return max(sqrt(sum(c*c for c in m.poynting(m.total_fields(
                        R, SIGMA, SPIN, V, x/R, r, pi/2, 2*pi*j/72, 'out', model)[0]))) for j in range(72))
                values = [peak(R*(1+i/8)) for i in range(40)]
                for near, far in zip(values, values[1:]):
                    self.assertLess(far, near, (model, x))

    def test_field_the_claim_would_need(self):
        for model, coefficient in (('bound', 1.2605985707), ('conductor', 1.5052613227)):
            field = m.field_needed(m.CLAIMED_PAIS_FLUX, coefficient)
            self.assertAlmostEqual(coefficient*EPS0*field**2*m.SPEED_CEILING/m.CLAIMED_PAIS_FLUX, 1, places=12)
            self.assertGreater(field/m.schwinger_field(), 60)
        self.assertAlmostEqual(m.field_needed(4.0, 1.0, 1.0)**2*EPS0, 4, places=12)
        for bad in ((0, 1.0), (1.0, 0), (1.0, 1.0, 0), (float('inf'), 1.0), (True, 1.0)):
            with self.assertRaises(ValueError):
                m.field_needed(*bad)

    def test_stationarity_condition_is_the_slope_of_the_gain(self):
        for model in m.MODELS:
            for x in (0.3, 0.9, 1.3, 2.5):
                h = 1e-5
                slope = (m.surface_gain(x+h, model)-m.surface_gain(x-h, model))/(2*h)
                self.assertAlmostEqual(m._gain_slope(x, model), slope/m.surface_gain(x, model), places=8)
            _, where = m.surface_gain_maximum(model)
            self.assertGreater(m._gain_slope(where-1e-6, model), 0)
            self.assertLess(m._gain_slope(where+1e-6, model), 0)
        self.assertAlmostEqual(m._bisect(lambda x: x*x-2, 0.0, 2.0), sqrt(2), places=15)
        with self.assertRaises(ValueError):
            m._bisect(lambda x: x*x+1, 0.0, 2.0)

    def test_searched_peak_matches_the_leading_order_formula(self):
        scale = SIGMA**2/EPS0
        for spin_speed, speed, x in ((300.0, 0.0, 1.3), (0.0, 50.0, 1.3), (300.0, 50.0, 1.3),
                                     (40.0, 50.0, 7.5)):
            searched = m.peak_surface_flux(R, SIGMA, spin_speed/R, speed, x/R)
            self.assertAlmostEqual(searched/(scale*m.surface_flux_coefficient(spin_speed, speed, x)),
                                   1, places=5)
        self.assertAlmostEqual(m.surface_flux_coefficient(3.0, 0.0, 1.3), 1.0, places=14)

    def test_closed_shell_outradiates_a_sheet(self):
        # A sheet radiates mu0 c K^2/8 per side on average. A closed shell has
        # no inward escape, so at an interior antinode it sends four times that
        # outward at its equator, twice on average and nothing at a node.
        sheet = m.MU0*C*(SIGMA*V)**2/8

        def equator(x):
            _, e_theta, b_phi = m.vibration_fields(R, SIGMA, V, x/R, R, pi/2, 'out')
            return (e_theta*b_phi.conjugate()).real/(2*m.MU0)/sheet
        self.assertAlmostEqual(equator(pi/2), 4, places=12)
        self.assertAlmostEqual(equator(7*pi/2), 4, places=11)
        self.assertLess(equator(3*pi), 1e-25)
        self.assertAlmostEqual(sum(equator(40+i*pi/400) for i in range(400))/400, 2, places=11)

    def test_interior_reactive_flux(self):
        limit = m.interior_flux_coefficient(50.0)
        self.assertAlmostEqual(limit, 0.0844313, places=7)
        self.assertEqual(m.interior_flux_coefficient(3.0), limit)
        self.assertLess(m.interior_flux_coefficient(0.5), limit)
        # Search the interior of a shell with kR = 6 directly from the fields.
        x = 6.0
        k = x/R
        unit = x*x*SIGMA**2*V**2/(EPS0*C)
        # A product of two sinusoids in quadrature peaks at half the product of
        # their amplitudes; find the radius that maximizes it, then confirm
        # that peak by stepping the phase of the real fields.
        def amplitude(r):
            _, e_theta, b_phi = m.vibration_fields(R, SIGMA, V, k, r, pi/2)
            return abs(e_theta)*abs(b_phi)/(2*m.MU0)
        where = max((R*i/6000 for i in range(1, 6000)), key=amplitude)
        self.assertAlmostEqual(amplitude(where)/(limit*unit), 1, places=6)
        self.assertAlmostEqual(k*where, 1.25, places=1)
        stepped = max(sqrt(sum(c*c for c in m.poynting(
            m.total_fields(R, SIGMA, 0.0, V, k, where, pi/2, 2*pi*j/3600)[0]))) for j in range(3600))
        self.assertAlmostEqual(stepped/(limit*unit), 1, places=5)
        # The cycle average of that flux is zero: it is reactive.
        e_r, e_theta, b_phi = m.vibration_fields(R, SIGMA, V, k, 0.2*R, pi/2)
        self.assertLess(abs((e_theta*b_phi.conjugate()).real)/abs(e_theta*b_phi), 1e-12)

    def test_interior_energy_density_peaks_at_the_centre(self):
        x = 30.0
        k = x/R
        unit = x*x*SIGMA**2*V**2/(EPS0*C)
        e_r, e_theta, _ = m.vibration_fields(R, SIGMA, V, k, 1e-9*R, 0.0)
        centre = C*EPS0*(abs(e_r)**2+abs(e_theta)**2)/2
        self.assertAlmostEqual(centre/unit, m.INTERIOR_ENERGY_COEFFICIENT, places=10)
        for i in range(1, 200):
            e_r, e_theta, b_phi = m.vibration_fields(R, SIGMA, V, k, R*i/200, 1.1)
            electric = C*EPS0*(abs(e_r)**2+abs(e_theta)**2)/2
            magnetic = C*abs(b_phi)**2/(2*m.MU0)
            self.assertLessEqual(max(electric, magnetic), centre*(1+1e-9))

    def test_focus_flux_grows_as_frequency_times_radius_squared(self):
        self.assertAlmostEqual(m.focus_flux(1.0, 1e12)/m.focus_flux(1.0, 1e11), 100, places=9)
        self.assertAlmostEqual(m.focus_flux(10.0, 1e12)/m.focus_flux(1.0, 1e12), 100, places=9)
        for bad in ((0, 1e9), (1.0, 0), (1.0, float('nan')), (True, 1e9)):
            with self.assertRaises(ValueError):
                m.focus_flux(*bad)


class Conductor(unittest.TestCase):
    def test_tangential_field_vanishes_on_the_moving_surface(self):
        # On the displaced surface the Coulomb field has a tangential part
        # -sigma a sin(theta)/(eps0 R); the first-order field must cancel it.
        for x in FREQUENCIES+(0.8556,):
            k = x/R
            displacement = 1j*V/(k*C)
            for theta in (0.4, 1.3, 2.5):
                e_theta = m.vibration_fields(R, SIGMA, V, k, R, theta, 'out', 'conductor')[1]
                target = SIGMA*displacement*sin(theta)/(EPS0*R)
                self.assertLess(abs(e_theta-target)/abs(target), 1e-11)

    def test_no_field_enters_the_body(self):
        for r, theta in INSIDE:
            self.assertEqual(m.vibration_fields(R, SIGMA, V, 1.3/R, r, theta, None, 'conductor'),
                             (0j, 0j, 0j))

    def test_surface_currents_reproduce_the_fields(self):
        # Retarded Biot-Savart quadrature of each model's own surface current.
        # For the conductor the interior points must come out empty.
        unit = m.MU0*SIGMA*V
        for model in m.MODELS:
            for x in (0.3, 0.8556, 7.5):
                k = x/R
                radial, tangential = m.surface_current(R, SIGMA, V, k, model)
                for r, theta in ((0.3*R, 0.9), (0.7*R, 2.2), (1.5*R, 0.7), (4.0*R, 1.9)):
                    direct = m.magnetic_field_quadrature(R, k, r, theta, radial, tangential)
                    exact = m.vibration_fields(R, SIGMA, V, k, r, theta, None, model)[2]
                    self.assertLess(abs(direct-exact)/unit, 1e-10, (model, x, r))
        # Rigid motion alone does not leave the conductor's interior empty:
        # the induced current is what cancels the field there.
        radial, _ = m.surface_current(R, SIGMA, V, 3.0/R, 'conductor')
        rigid = m.magnetic_field_quadrature(R, 3.0/R, 0.5*R, 1.0, radial, -radial)
        self.assertGreater(abs(rigid)/unit, 0.1)
        with self.assertRaises(ValueError):
            m.magnetic_field_quadrature(R, 3.0/R, 1.01*R, 1.0, 1.0, 1.0)

    def test_power_force_and_low_frequency_limits(self):
        charge = 4*pi*R**2*SIGMA
        for x in FREQUENCIES+(0.8556,):
            k = x/R
            power = m.radiated_power(R, SIGMA, V, k, 'conductor')
            self.assertAlmostEqual(power*(1-x*x+x**4)/m.larmor_power(R, SIGMA, V, k), 1, places=13)
            for r in (1.0001*R, 3*R, 300*R):
                self.assertAlmostEqual(m.flux_through_sphere(R, SIGMA, V, k, r, 8, 'conductor')/power,
                                       1, places=11)
            force = m.self_force(R, SIGMA, V, k, 'conductor')
            stress = m.self_force_from_fields(R, SIGMA, V, k, 8, 'conductor')
            self.assertLess(abs(stress-force)/abs(force), 1e-12)
            self.assertAlmostEqual(-0.5*(force*V).real/power, 1, places=12)
            for r, theta in OUTSIDE:
                self.assertLess(m.faraday_residual(R, SIGMA, V, k, r, theta, 'conductor'), 1e-8)
        x = 1e-3
        force = m.self_force(R, SIGMA, V, x/R, 'conductor')
        self.assertAlmostEqual(force.imag/(x/R*C*V*m.electromagnetic_mass(R, SIGMA)), 1, delta=x*x)
        self.assertAlmostEqual(force.real/(-charge**2*(x/R)**2*V/(6*pi*EPS0*C)), 1, delta=x*x)
        # Relative to the Larmor power it falls as 1/(kR)^4. At a fixed speed
        # the power itself peaks at kR = 1 and falls as 1/(kR)^2 beyond.
        self.assertLess(m.radiated_power(R, SIGMA, V, 10/R, 'conductor')
                        / m.larmor_power(R, SIGMA, V, 10/R), 1.1e-4)
        powers = [m.radiated_power(R, SIGMA, V, x/R, 'conductor') for x in (0.5, 0.99, 1.0, 1.01, 2.0, 20.0, 40.0)]
        self.assertEqual(max(powers), powers[2])
        self.assertAlmostEqual(powers[5]/powers[6], 4, delta=0.01)

    def test_surface_gain_has_its_analytic_maximum(self):
        gain, where = m.surface_gain_maximum('conductor')
        t = sqrt(3)-1
        self.assertAlmostEqual(gain, sqrt((1+t)/(1-t+t*t)), places=12)
        self.assertAlmostEqual(where, sqrt(t), places=14)
        self.assertAlmostEqual(gain, 1.4678898, places=7)
        self.assertAlmostEqual(m.surface_gain(1e-6, 'conductor'), 1, places=11)
        self.assertAlmostEqual(m.surface_gain(50.0, 'conductor')*50, 1, places=3)

    def test_balance_and_peak_flux(self):
        for phase in (0.0, 1.9, 4.4):
            parts = m.poynting_balance(R, SIGMA, SPIN, FAST, 0.8556/R, 1.1*R, 2.5*R, phase, 48, 'conductor')
            self.assertLess(abs(parts['residual']), 1e-9)
        scale = SIGMA**2/EPS0
        for spin_speed, speed, x in ((0.0, 50.0, 0.8556), (300.0, 50.0, 0.8556), (40.0, 50.0, 4.0)):
            searched = m.peak_surface_flux(R, SIGMA, spin_speed/R, speed, x/R, 48, 'conductor')
            self.assertAlmostEqual(
                searched/(scale*m.surface_flux_coefficient(spin_speed, speed, x, 'conductor')), 1, places=5)

    def test_unknown_boundary_condition_is_refused(self):
        for call in (lambda: m.vibration_fields(R, SIGMA, V, 1.3/R, 2*R, 1.0, None, 'dielectric'),
                     lambda: m.radiated_power(R, SIGMA, V, 1.3/R, 'dielectric'),
                     lambda: m.self_force(R, SIGMA, V, 1.3/R, 'dielectric'),
                     lambda: m.surface_gain(1.0, 'dielectric')):
            with self.assertRaises(ValueError):
                call()


class BackReaction(unittest.TestCase):
    def test_the_self_force_never_feeds_the_motion(self):
        # Relevant to the MHO row: at every frequency and under either boundary
        # condition, the work done by the field on the vibrating charge over a
        # cycle is minus the radiated power. It is never positive.
        for model in m.MODELS:
            for i in range(1, 2001):
                k = (i/40)/R
                self.assertLessEqual(0.5*(m.self_force(R, SIGMA, V, k, model)*V).real,
                                     1e-9*m.larmor_power(R, SIGMA, V, k), (model, i))


class SheetAndRigidLimit(unittest.TestCase):
    def test_neither_sphere_approaches_the_free_sheet(self):
        for x in (0.05, 0.7, pi/2, 3.0, 7.5, 40.0):
            self.assertAlmostEqual(m.sheet_ratio(x), 4*sin(x)**2, delta=1e-11)
            self.assertAlmostEqual(m.sheet_ratio(x, 'conductor'), 4*x*x/(1+x*x), delta=1e-11)
        self.assertLess(m.sheet_ratio(pi), 1e-25)
        self.assertAlmostEqual(m.sheet_ratio(1e3, 'conductor'), 4, places=5)
        # At large kR the conductor's surface current is its gain, which falls as 1/kR.
        current = abs(m.surface_current(R, SIGMA, V, 40/R, 'conductor')[1])/(SIGMA*V)
        self.assertAlmostEqual(current, m.surface_gain(40.0, 'conductor'), places=12)
        self.assertAlmostEqual(current*40, 1, delta=1e-3)
        for bad in (0, -1.0, float('nan'), True):
            with self.assertRaises(ValueError):
                m.sheet_ratio(bad)

    def test_sound_speed_bound_from_independent_constants(self):
        speed = m.sound_speed_bound()
        self.assertAlmostEqual(speed/(299792458.0/137.035999084/sqrt(2*1836.15267343)), 1, places=9)
        self.assertAlmostEqual(speed/36100, 1, places=4)
        self.assertAlmostEqual(m.rigid_wavenumber_ceiling()*C/speed, 1, places=14)
        self.assertLess(m.rigid_wavenumber_ceiling(), 1.3e-4)

    def test_slow_rigid_motion_carries_the_static_field(self):
        # B = v x E/c^2 for either boundary condition; the departure is of order (kr)^2.
        for x in (1e-3, 1e-2, 1e-1):
            self.assertAlmostEqual(m.convected_field_deviation(x, 1.0)/(x*x/3), 1, delta=2*x)
            self.assertAlmostEqual(m.convected_field_deviation(x, 1.0, 'conductor')
                                   / (x*x/sqrt(1-x*x+x**4)), 1, delta=1e-7)
            self.assertLess(m.convected_field_deviation(x, 3.0), 6*x*x)
            self.assertLess(m.convected_field_deviation(x, 3.0, 'conductor'), 6*x*x)
        with self.assertRaises(ValueError):
            m.convected_field_deviation(1e-3, 0.5)


class Report(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = m.report()

    def test_report_is_a_finite_receipt(self):
        r = self.r
        self.assertIs(r['physical_success'], False)
        self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)
        self.assertLess(r['rotation_quadrature_relative_error'], 1e-9)
        self.assertAlmostEqual(r['rotation_surface_coefficient'], 1/3, places=14)
        for value in r['rigid'].values():
            self.assertTrue(isfinite(value))
        for model in m.MODELS:
            section = r[model]
            for key, value in section.items():
                if isinstance(value, float):
                    self.assertTrue(isfinite(value), key)
            for key in ('jefimenko_field_error', 'faraday_relative_residual',
                        'flux_radius_relative_error', 'self_force_relative_error',
                        'power_balance_relative_error', 'poynting_residual_outside',
                        'source_balance_residual'):
                self.assertLess(section[key], 1e-9, (model, key))
            self.assertAlmostEqual(section['searched_surface_coefficient']
                                   / section['combined_surface_coefficient'], 1, places=6)
        self.assertAlmostEqual(r['bound']['sheet_ratio_at_antinode'], 4, places=12)
        self.assertAlmostEqual(r['bound']['sheet_ratio_cavity_average'], 2, places=12)
        self.assertAlmostEqual(r['conductor']['sheet_ratio_at_kR_40'], 4*1600/1601, places=12)
        self.assertLess(r['bound']['potential_quadrature_relative_error'], 1e-9)
        self.assertLess(r['bound']['poynting_residual_inside'], 1e-9)
        self.assertEqual(r['conductor']['interior_field_over_surface_field'], 0.0)
        self.assertAlmostEqual(r['conductor']['induced_charge_over_slow_limit'],
                               1/sqrt(1-0.05**2+0.05**4), places=11)

    def test_surface_result_holds_at_every_frequency(self):
        # The surface coefficient is the maximum over all kR, so the surface
        # flux cannot exceed it at any vibration frequency.
        for model, orders in (('bound', 17.952), ('conductor', 17.875)):
            section = self.r[model]
            self.assertIs(section['ten_orders_met_at_surface'], True)
            self.assertGreater(section['field_needed_over_schwinger'], 60)
            self.assertAlmostEqual(section['field_needed_for_claim_V_m']/m.SURFACE_FIELD_CEILING,
                                   sqrt(section['claim_over_surface_peak']), delta=1e-3)
            self.assertAlmostEqual(section['orders_below_claim_at_surface'], orders, places=3)
            for i in range(1, 3000):
                self.assertLessEqual(m.surface_flux_coefficient(1.0, 1.0, i/30, model),
                                     section['combined_surface_coefficient']*(1+1e-12))

    def test_inside_the_rigid_limit_the_two_bodies_agree(self):
        rigid, bound = self.r['rigid'], self.r['bound']
        self.assertAlmostEqual(rigid['kR_ceiling'], m.sound_speed_bound()/C, places=18)
        self.assertAlmostEqual(rigid['frequency_radius_ceiling_Hz_m']*2*pi, rigid['sound_speed_bound_m_s'],
                               places=6)
        # Static limit: a third of the spin speed and the whole vibration speed, in quadrature.
        self.assertAlmostEqual(rigid['combined_surface_coefficient'], sqrt(10)/3, places=7)
        for model in m.MODELS:
            self.assertAlmostEqual(m.surface_flux_coefficient(1.0, 1.0, rigid['kR_ceiling'], model),
                                   sqrt(10)/3, places=7)
        self.assertLess(rigid['surface_gain_deviation'], 2e-8)
        # The expansion in amplitude is not small here; the slow-motion argument carries the result.
        self.assertAlmostEqual(rigid['amplitude_over_radius'], m.SPEED_CEILING/(rigid['kR_ceiling']*C), places=12)
        self.assertGreater(rigid['amplitude_over_radius'], 0.25)
        for model in m.MODELS:
            self.assertLess(self.r[model]['amplitude_over_radius_at_maximum'], 1e-4)
        self.assertLess(rigid['convected_field_deviation'], 1e-7)
        self.assertIs(rigid['ten_orders_met'], True)
        self.assertAlmostEqual(rigid['orders_below_claim'], 18.030, places=3)
        # The interior flux of the bound shell is nothing here ...
        self.assertLess(rigid['interior_flux_W_m2'], 1e-2)
        self.assertGreater(rigid['surface_peak_flux_W_m2'], 9e14)
        # ... and the corner where it matters lies ten orders beyond rigid motion.
        self.assertGreater(rigid['ten_orders_threshold_over_rigid_limit'], 5e10)
        self.assertAlmostEqual(rigid['ten_orders_threshold_over_rigid_limit']
                               * rigid['frequency_radius_ceiling_Hz_m']
                               / bound['ten_orders_frequency_radius_Hz_m'], 1, places=12)

    def test_only_bound_charge_has_an_interior_focus(self):
        bound, conductor = self.r['bound'], self.r['conductor']
        self.assertIs(conductor['ten_orders_met_everywhere'], True)
        self.assertEqual(conductor['smallest_orders_below_claim'],
                         conductor['orders_below_claim_at_surface'])
        # With every ceiling taken at once the interior focus comes closer,
        # but the claim stays out of reach.
        self.assertIs(bound['ten_orders_met_everywhere'], False)
        self.assertAlmostEqual(bound['smallest_orders_below_claim'], 6.960, places=3)
        self.assertGreater(bound['smallest_orders_below_claim'], 6)
        self.assertEqual(len(bound['focus']), 9)
        for row in bound['focus']:
            product = row['radius_m']*row['frequency_Hz']
            self.assertEqual(row['orders_below_claim'] > 10,
                             product < bound['ten_orders_frequency_radius_Hz_m'], row)
            self.assertGreaterEqual(row['peak_anywhere_W_m2'], bound['surface_peak_flux_W_m2'])


if __name__ == '__main__':
    unittest.main()
