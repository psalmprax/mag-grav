"""Checks of the body-of-revolution solver in max_cone.py.

The solver fits ring sources to boundary conditions, so its own residuals say
only that the fit closed. Each test here compares it with something that does
not share that fit: the direct azimuthal sum behind a closed-form kernel, a
field equation by finite differences, the closed forms for a spheroid, the
exact conducting sphere of max_sphere.py, the power that reaches infinity
against the power fed in at the surface, or a body with more nodes.
"""
from functools import lru_cache
import json
from math import cos, hypot, isfinite, log10, pi, radians, sin, sqrt
from pathlib import Path
import unittest

from mpmath import mp, mpc
import numpy as np
from scipy.integrate import quad

from omega import max_cone as m
from omega import max_sphere as sphere
from omega.priority_bounds import CLAIMED_PAIS_FLUX, EPS0, SPEED_CEILING, SURFACE_FIELD_CEILING
import verify_receipts

HERE = Path(m.__file__).resolve().parent
PROLATE, OBLATE = (0.5, 1.0), (1.0, 0.5)


@lru_cache(maxsize=None)
def report():
    return m.report()


@lru_cache(maxsize=None)
def spheroid_statics(equatorial, polar, nodes=300):
    return m.Statics(m.Body(m.spheroid(equatorial, polar), nodes=nodes))


@lru_cache(maxsize=None)
def cone_statics(nodes):
    return m.Statics(m.cone_body(nodes=nodes, **m.CONES['half_angle_30']))


def inside(rho, z, meridian_rho, meridian_z):
    """Even-odd test against the meridian, which the axis closes."""
    count = np.zeros(len(rho), dtype=int)
    for i in range(len(meridian_rho)-1):
        r0, r1, z0, z1 = meridian_rho[i], meridian_rho[i+1], meridian_z[i], meridian_z[i+1]
        if z0 == z1:
            continue
        crosses = (z0 > z) != (z1 > z)
        count += crosses & (r0+(z-z0)*(r1-r0)/(z1-z0) > rho)
    return count % 2 == 1


class Geometry(unittest.TestCase):
    def test_cone_meridian_is_closed_smooth_and_outward(self):
        for angle, tip, edge in ((30, 0.05, 0.1), (15, 0.05, 0.1), (30, 0.025, 0.1), (60, 0.2, 0.3)):
            segments = m.rounded_cone(radians(angle), tip, edge)
            self.assertEqual(len(segments), 4)
            ends = [[np.array([v[0] for v in segment(np.array([p]))[:4]]) for p in (0.0, 1.0)]
                    for segment in segments]
            # Apex and base centre lie on the axis, with the normal along it.
            np.testing.assert_allclose(ends[0][0][[0, 2, 3]], [0, 0, 1], atol=1e-15)
            np.testing.assert_allclose(ends[-1][1][[0, 2, 3]], [0, 0, -1], atol=1e-15)
            for (_, last), (first, _) in zip(ends, ends[1:]):
                np.testing.assert_allclose(last, first, atol=1e-13)       # position and normal both join
            p = np.linspace(0, 1, 201)
            widest = 0.0
            for segment in segments:
                rho, z, n_rho, n_z, speed = segment(p)
                np.testing.assert_allclose(np.hypot(n_rho, n_z), 1, atol=1e-14)
                self.assertTrue((n_rho >= -1e-15).all())
                self.assertTrue((rho >= -1e-15).all())
                # The normal is perpendicular to the curve, and speed is its parametric speed.
                d_rho, d_z = np.gradient(rho, p), np.gradient(z, p)
                inner = slice(2, -2)
                np.testing.assert_allclose((n_rho*d_rho+n_z*d_z)[inner]/speed[inner], 0, atol=2e-4)
                np.testing.assert_allclose(np.hypot(d_rho, d_z)[inner], speed[inner], rtol=2e-4)
                widest = max(widest, rho.max())
            self.assertAlmostEqual(widest, 1.0, places=4)
            # The flank makes the stated angle with the axis and the cap has the stated radius.
            rho, z = segments[1](np.array([0.0, 1.0]))[:2]
            self.assertAlmostEqual((rho[1]-rho[0])/(z[0]-z[1]), np.tan(radians(angle)), places=12)
            rho, z = segments[0](np.array([0.0, 0.5, 1.0]))[:2]
            centre = z[0]-tip
            np.testing.assert_allclose(np.hypot(rho, z-centre), tip, rtol=1e-13)

    def test_spheroid_meridian(self):
        (point,) = m.spheroid(*PROLATE)
        rho, z, n_rho, n_z, _ = point(np.linspace(0, 1, 11))
        np.testing.assert_allclose((rho/0.5)**2+z**2, 1, atol=1e-14)
        norm = np.hypot(rho/0.25, z)
        np.testing.assert_allclose(n_rho, rho/0.25/norm, atol=1e-14)
        np.testing.assert_allclose(n_z, z/norm, atol=1e-14)

    def test_refused_shapes(self):
        for axes in ((0.0, 1.0), (1.0, -1.0)):
            with self.assertRaises(ValueError):
                m.spheroid(*axes)
        for arguments in ((0.0, 0.05, 0.1), (pi/2, 0.05, 0.1), (0.5, 0.0, 0.1), (0.5, 0.05, 0.0),
                          (0.5, 0.05, 1.0), (0.5, 2.0, 0.1), (0.5, 0.05, 0.1, 0.0)):
            with self.assertRaises(ValueError):
                m.rounded_cone(*arguments)


class Nodes(unittest.TestCase):
    def test_sphere_nodes_and_sources(self):
        body = m.Body(m.spheroid(1.0, 1.0), nodes=64)
        np.testing.assert_allclose(np.hypot(body.rho, body.z), 1, atol=1e-14)
        np.testing.assert_allclose(body.local, 1, rtol=1e-6)               # the inscribed ball is the sphere
        np.testing.assert_allclose(np.hypot(body.inner[0], body.inner[1]), 1-body.depth*body.local[1::2], atol=1e-14)
        np.testing.assert_allclose(np.hypot(body.outer[0], body.outer[1]), 1+body.depth*body.local[1::2], atol=1e-14)
        self.assertEqual(len(body.inner[0]), 32)
        self.assertAlmostEqual(body.weight.sum(), body.length, places=9)
        self.assertAlmostEqual(body.length, pi, places=5)
        self.assertAlmostEqual(body.radius, 1.0, places=15)
        # Check points sit between the nodes, and their areas add up to the sphere's.
        self.assertEqual(len(body.check[0]), 63)
        self.assertAlmostEqual(body.check_area.sum()/(4*pi), 1, places=2)

    def test_cone_nodes_crowd_at_tip_and_joins_and_sources_stay_on_their_side(self):
        body = m.cone_body(nodes=400, **m.CONES['half_angle_30'])
        self.assertAlmostEqual(body.radius, 1.0, places=14)
        self.assertLess(body.local.min(), 1e-3)
        self.assertGreater(body.local.max(), 0.2)
        # On the tip cap the inscribed ball is the cap itself.
        cap = body.z > 1.70
        self.assertTrue(cap.any())
        self.assertLessEqual(body.local[cap].max(), 0.05*(1+1e-6))
        rho, z = body.sample(400)[:2]
        self.assertTrue(inside(body.inner[0], body.inner[1], rho, z).all())
        self.assertFalse(inside(body.outer[0], body.outer[1], rho, z).any())
        self.assertTrue((body.inner[0] > 0).all())
        # The node weights are a midpoint rule in the graded variable: good to a part in a thousand here.
        self.assertAlmostEqual(body.weight.sum()/body.length, 1, delta=5e-3)

    def test_refused_bodies(self):
        segments = m.spheroid(1.0, 1.0)
        for options in (dict(nodes=8), dict(nodes=64.0), dict(nodes=True), dict(ratio=0), dict(ratio=2.0),
                        dict(depth=1.0), dict(depth=0.0), dict(grading=0.0), dict(floor=0.0), dict(floor=2.0)):
            with self.assertRaises(ValueError):
                m.Body(segments, **options)

    def test_largest_finds_a_maximum_between_sample_points(self):
        body = m.Body(m.spheroid(1.0, 1.0), nodes=32)
        target = 0.3217
        found = body.largest(lambda q: -(q[1]-target)**2, per_segment=10)
        self.assertAlmostEqual(found['at_z'], target, places=7)
        self.assertAlmostEqual(found['at_rho'], sqrt(1-target**2), places=7)
        self.assertGreater(found['coefficient'], -1e-14)
        # The coarse sample alone would have missed it by the sample spacing.
        coarse = max(-(cos(pi*i/10)-target)**2 for i in range(11))
        self.assertLess(coarse, -1e-4)
        # A maximum at the end of the meridian is found as well.
        pole = body.largest(lambda q: q[1], per_segment=10)
        self.assertAlmostEqual(pole['coefficient'], 1.0, places=14)
        self.assertLess(pole['at_rho'], 1e-6)

    def test_golden_section(self):
        at, value = m._golden(lambda x: -(x-0.3)**2, 0.0, 1.0)
        self.assertAlmostEqual(at, 0.3, places=7)
        self.assertGreater(value, -1e-15)
        self.assertEqual(m._golden(lambda x: x, 0.0, 1.0), (1.0, 1.0))
        self.assertEqual(m._golden(lambda x: -x, 0.0, 1.0), (0.0, 0.0))


class Kernels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(7)
        cls.source = (rng.uniform(0.05, 1.0, 12), rng.uniform(-1, 1, 12), np.full(12, 0.1))
        cls.rho = np.concatenate([rng.uniform(0.02, 1.5, 60), rng.uniform(1e-6, 1e-2, 10), [1e-9, 0.0]])
        cls.z = rng.uniform(-1.2, 1.2, 72)
        distance = np.hypot(cls.rho[:, None]-cls.source[0][None, :], cls.z[:, None]-cls.source[1][None, :])
        cls.clear = distance > 0.1                                         # where the direct sum is itself accurate
        # Field points well away from every ring, for finite differences.
        cls.far_rho = np.concatenate([rng.uniform(1.4, 2.0, 12), rng.uniform(1e-3, 1e-2, 6)])
        cls.far_z = np.concatenate([rng.uniform(-1.5, 1.5, 12), rng.choice([-1.0, 1.0], 6)*rng.uniform(1.4, 1.8, 6)])

    def assert_close(self, got, expected, tolerance, where=None, label=''):
        where = np.ones(expected.shape, dtype=bool) if where is None else where
        self.assertLess(np.max(np.abs(got-expected)[where])/np.max(np.abs(expected)[where]), tolerance, label)

    def test_static_kernels_match_direct_azimuthal_sums(self):
        direct = m._ring_sums(self.rho, self.z, self.source)
        closed = m._static_sums(self.rho, self.z, self.source)
        self.assertEqual(set(closed), {'potential', 'e_rho', 'e_z', 'dz_e_rho', 'dz_e_z', 'a_phi', 'b_rho', 'b_z'})
        for name, values in closed.items():
            self.assertTrue(np.isfinite(values).all(), name)
            self.assert_close(values, direct[name], 1e-10, self.clear, name)

    def test_ring_potential_on_its_axis(self):
        a = 0.7
        source = (np.array([a]), np.array([0.2]), np.array([0.1]))
        z = np.array([-0.9, 0.2, 1.3])
        sums = m._static_sums(np.zeros(3), z, source)
        np.testing.assert_allclose(sums['potential'][:, 0], 1/np.sqrt(a*a+(z-0.2)**2), rtol=1e-13)
        np.testing.assert_allclose(sums['e_z'][:, 0], (z-0.2)/(a*a+(z-0.2)**2)**1.5, rtol=1e-13, atol=1e-15)
        np.testing.assert_allclose(sums['e_rho'][:, 0], 0, atol=1e-15)
        np.testing.assert_allclose(sums['a_phi'][:, 0], 0, atol=1e-15)

    def test_static_field_kernels_are_derivatives_of_the_potentials(self):
        h = 1e-5
        rho, z = self.far_rho, self.far_z

        def at(d_rho, d_z):
            return m._static_sums(rho+d_rho, z+d_z, self.source)
        here, up, down, out, back = at(0, 0), at(0, h), at(0, -h), at(h, 0), at(-h, 0)
        r = rho[:, None]
        for name, expected in (
                ('e_z', -(up['potential']-down['potential'])/(2*h)),
                ('e_rho', -(out['potential']-back['potential'])/(2*h)),
                ('dz_e_z', (up['e_z']-down['e_z'])/(2*h)),
                ('dz_e_rho', (up['e_rho']-down['e_rho'])/(2*h)),
                ('b_rho', -(up['a_phi']-down['a_phi'])/(2*h)),
                ('b_z', ((r+h)*out['a_phi']-(r-h)*back['a_phi'])/(2*h*r))):
            self.assert_close(here[name], expected, 1e-6, label=name)
        # No charge and no current off the rings: div E = 0 and the azimuthal curl of B vanishes.
        divergence = (((r+h)*out['e_rho']-(r-h)*back['e_rho'])/(2*h*r)+here['dz_e_z'])
        self.assertLess(np.max(np.abs(divergence))/np.max(np.abs(here['dz_e_z'])), 1e-6)
        curl = (up['b_rho']-down['b_rho'])/(2*h)-(out['b_z']-back['b_z'])/(2*h)
        self.assertLess(np.max(np.abs(curl))/np.max(np.abs(here['b_z'])), 1e-5)

    def test_helmholtz_kernels_match_direct_azimuthal_sums(self):
        for k in (0.05, 1.0, 6.0, 16.0, 30.0):
            direct = m._ring_sums(self.rho, self.z, self.source, k)
            fast = m._wave_sums(self.rho, self.z, self.source, k)
            self.assertEqual(set(fast), {'wave', 'wave_rho', 'wave_z'})
            for name, values in fast.items():
                self.assertTrue(np.isfinite(values).all(), name)
                self.assert_close(values, direct[name], 1e-8, self.clear, (k, name))

    def test_helmholtz_kernel_satisfies_its_equation(self):
        h = 1e-4
        rho, z = self.far_rho[:12], self.far_z[:12]
        r = rho[:, None]
        for k in (0.7, 5.0, 16.0):
            def at(d_rho, d_z):
                return m._wave_sums(rho+d_rho, z+d_z, self.source, k)
            here, up, down, out, back = at(0, 0), at(0, h), at(0, -h), at(h, 0), at(-h, 0)
            self.assert_close(here['wave_rho'], (out['wave']-back['wave'])/(2*h), 1e-5, label=k)
            self.assert_close(here['wave_z'], (up['wave']-down['wave'])/(2*h), 1e-5, label=k)
            # u exp(i phi) with u = W(rho, z): W_rr + W_r/rho + W_zz - W/rho^2 + k^2 W = 0.
            second = (out['wave_rho']-back['wave_rho'])/(2*h)+(up['wave_z']-down['wave_z'])/(2*h)
            residual = second+here['wave_rho']/r-here['wave']/r**2+k*k*here['wave']
            self.assertLess(np.max(np.abs(residual))/np.max(np.abs(k*k*here['wave'])+np.abs(second)), 1e-5, k)

    def test_close_pairs_converge_at_sixth_order_however_small_the_gap(self):
        rng = np.random.default_rng(5)
        n = 2000
        a, zs = rng.uniform(0.02, 1.0, n), rng.uniform(-1, 1, n)
        gap = 10**rng.uniform(-6, -0.5, n)*np.sqrt(a)
        angle = rng.uniform(0, 2*pi, n)
        rho, z = np.abs(a+gap*np.cos(angle)), zs+gap*np.sin(angle)
        for k, bound in ((8.0, 1e-9), (30.0, 1e-6)):
            reference = m._wave_pairs_close(rho, z, a, zs, k, 2048)
            errors = [max(float(np.max(np.abs(got-ref))) for got, ref in
                          zip(m._wave_pairs_close(rho, z, a, zs, k, count), reference)) for count in (64, 128)]
            self.assertLess(errors[1], bound, k)
            self.assertGreater(errors[0]/errors[1], 30, k)                # 2^6 = 64 at sixth order
        # The rule _wave_sums picks keeps the error at the smallest gaps below 3e-7.
        for k, count in ((6.0, 64), (24.0, 128), (60.0, 256)):
            reference = m._wave_pairs_close(rho, z, a, zs, k, 4096)
            error = max(float(np.max(np.abs(got-ref))) for got, ref in
                        zip(m._wave_pairs_close(rho, z, a, zs, k, count), reference))
            self.assertLess(error, 3e-7, k)

    def test_gradient_remainder_series_joins_its_closed_form(self):
        mp.dps = 40
        for y in (1e-6, 0.3, 1-1e-9, 1+1e-9, 2.5, 9.0, 40.0):
            x = mpc(0, y)
            exact = complex((mp.exp(x)*(x-1)+1-x**2/2-x**4/8-5*x**6/720)/x**3)
            real, imag = m._slope_parts(np.array([y]))
            self.assertAlmostEqual(real[0], exact.real, delta=5e-14*max(1, abs(exact.real)), msg=y)
            self.assertAlmostEqual(imag[0], exact.imag, delta=5e-14*max(1, abs(exact.imag)), msg=y)


class SpheroidClosedForms(unittest.TestCase):
    def test_sphere(self):
        for radius in (1.0, 2.5):
            ref = m.spheroid_reference(radius, radius)
            for key, value in (('capacitance', 1), ('demagnetising_factor', 1/3), ('field_enhancement', 1),
                               ('translation', 1), ('spin', 1/3), ('combined', sqrt(10)/3)):
                self.assertAlmostEqual(ref[key], value, places=13, msg=key)
        self.assertAlmostEqual(m.SPHERE_COMBINED, sqrt(10)/3, places=15)

    def test_capacitance_area_and_demagnetising_factor_by_quadrature(self):
        for a, c in (PROLATE, OBLATE, (1.0, 0.2), (0.2, 1.0), (1.0, 1.0001), (1.0001, 1.0)):
            ref = m.spheroid_reference(a, c)

            def element(eta):                                             # 2 pi rho ds per unit eta
                return 2*pi*a*sin(eta)*hypot(a*cos(eta), c*sin(eta))

            def density(eta):                                             # for unit charge
                return 1/(4*pi*a*a*c)/sqrt((sin(eta)/a)**2+(cos(eta)/c)**2)
            area = quad(element, 0, pi, epsabs=0, epsrel=1e-13)[0]
            charge = quad(lambda eta: density(eta)*element(eta), 0, pi, epsabs=0, epsrel=1e-13)[0]
            self.assertAlmostEqual(charge, 1, places=11)
            # A conductor is an equipotential, so the potential at its centre is Q/C.
            centre = quad(lambda eta: density(eta)*element(eta)/(4*pi*hypot(a*sin(eta), c*cos(eta))),
                          0, pi, epsabs=0, epsrel=1e-13)[0]
            self.assertAlmostEqual(1/(4*pi*a*centre)/ref['capacitance'], 1, places=10, msg=(a, c))
            peak = max(density(0.0), density(pi/2))
            self.assertAlmostEqual(peak*area/ref['field_enhancement'], 1, places=10, msg=(a, c))
            factor = quad(lambda s: a*a*c/2/((s+c*c)**1.5*(s+a*a)), 0, np.inf, epsabs=0, epsrel=1e-13)[0]
            self.assertAlmostEqual(factor/ref['demagnetising_factor'], 1, places=9, msg=(a, c))

    def test_largest_fluxes_have_closed_forms(self):
        # Prolate and long enough: the maxima lie between pole and equator.
        for a, c in (PROLATE, (0.2, 1.0)):
            ref = m.spheroid_reference(a, c)
            e, kappa = sqrt(1-(a/c)**2), (c/a)**2-1
            self.assertAlmostEqual(ref['translation'], 2/(3*sqrt(3))/e, places=12)
            self.assertAlmostEqual(ref['spin'], ref['demagnetising_factor']/(2*sqrt(kappa)), places=12)
        # Prolate but short: both maxima are at the equator.
        ref = m.spheroid_reference(1.0, 1.1)
        self.assertAlmostEqual(ref['translation'], 1/1.1**2, places=12)
        self.assertAlmostEqual(ref['spin'], ref['demagnetising_factor']/1.1**2, places=12)
        self.assertAlmostEqual(ref['combined'], hypot(1, ref['demagnetising_factor'])/1.1**2, places=12)
        # Oblate: field, translation flux and spin flux all peak at the equator.
        for c in (0.9, 0.5, 0.2):
            ref = m.spheroid_reference(1.0, c)
            self.assertAlmostEqual(ref['translation'], 1, places=13)
            self.assertAlmostEqual(ref['spin'], ref['demagnetising_factor'], places=13)
            self.assertAlmostEqual(ref['combined'], hypot(1, ref['demagnetising_factor']), places=13)

    def test_supremum_over_oblate_spheroids_is_root_two(self):
        values = [m.spheroid_reference(1.0, c)['combined'] for c in (1.0, 0.5, 0.2, 0.05, 1e-3, 1e-5)]
        self.assertEqual(values, sorted(values))
        self.assertTrue(all(value < sqrt(2) for value in values))
        self.assertGreater(values[-1], 1.4142)
        self.assertAlmostEqual(values[0], sqrt(10)/3, places=13)

    def test_refused_axes(self):
        for axes in ((0.0, 1.0), (1.0, 0.0), (-1.0, 1.0)):
            with self.assertRaises(ValueError):
                m.spheroid_reference(*axes)


class SpheroidFits(unittest.TestCase):
    def test_rest_reproduces_the_closed_form_density(self):
        for a, c in (PROLATE, OBLATE):
            statics = spheroid_statics(a, c)
            body = statics.body
            # Q/(4 pi a^2 c) (rho^2/a^4 + z^2/c^4)^(-1/2), over its peak: c at a pole, a at the equator.
            exact = 1/np.sqrt(body.rho**2/a**4+body.z**2/c**4)/max(a, c)
            np.testing.assert_allclose(statics.node_sigma, exact, rtol=1e-10)
            # Peak field is one by construction, at the pole of the prolate body and the equator of the oblate one.
            points = body.sample(64)
            self.assertAlmostEqual(statics.sigma(points).max(), 1, places=12)
            self.assertAlmostEqual(statics.peak_rho, 0.0 if c > a else a, places=6)
            self.assertLess(statics.potential_residual, 1e-11)
            self.assertLess(abs(statics.gauss_residual()), 1e-12)
            ref = m.spheroid_reference(a, c)
            self.assertAlmostEqual(statics.capacitance()/ref['capacitance'], 1, places=12)
            self.assertAlmostEqual(statics.enhancement()/ref['field_enhancement'], 1, places=11)

    def test_spin_reproduces_the_uniformly_magnetised_spheroid(self):
        for a, c in (PROLATE, OBLATE, (1.0, 1.0)):
            statics = spheroid_statics(a, c)
            body = statics.body
            factor = m.spheroid_reference(a, c)['demagnetising_factor']
            magnetisation = statics.charge/(4*pi*c)                       # omega Q/(4 pi c) at unit spin
            points = [v[1:-1] for v in body.sample(40)]
            outside = statics.spin_field(points)
            np.testing.assert_allclose(np.abs(outside), factor*magnetisation*np.abs(points[2]),
                                       rtol=1e-9, atol=1e-11*magnetisation)
            # Inside, the field is uniform: (1 - N) M along the axis.
            rho = a*np.array([0.05, 0.3, 0.6, 0.2])
            z = c*np.array([0.1, -0.5, 0.3, 0.7])
            sums = m._static_sums(rho, z, body.outer)
            along, across = sums['b_z']@statics.inside_currents, sums['b_rho']@statics.inside_currents
            np.testing.assert_allclose(np.abs(along), (1-factor)*magnetisation, rtol=1e-9)
            self.assertEqual(len(set(np.sign(along))), 1)
            np.testing.assert_allclose(across, 0, atol=1e-9*magnetisation)
            self.assertLess(statics.spin_residual, 1e-10)

    def test_report_agrees_with_the_closed_forms(self):
        fitted, closed = report()['fitted']['spheroids'], report()['closed_form']['spheroids']
        self.assertEqual(set(fitted), set(m.SPHEROIDS))
        for name, row in fitted.items():
            bound = 1e-8 if name == 'oblate_1_to_5' else 1e-11
            self.assertEqual(row['nodes'], m.SPHEROID_NODES)
            for key in ('capacitance_deviation', 'field_enhancement_deviation', 'translation_deviation',
                        'spin_deviation', 'combined_deviation', 'potential_residual', 'gauss_residual'):
                self.assertLess(row[key], bound, (name, key))
            self.assertLess(row['spin_residual'], 1e-7, name)
            for kind in ('translation', 'spin', 'combined'):
                self.assertAlmostEqual(row[kind]/closed[name][kind], 1, places=8, msg=(name, kind))
        self.assertAlmostEqual(closed['oblate_1_to_2']['combined'], 1.1304601443, places=9)
        self.assertAlmostEqual(closed['oblate_1_to_5']['combined'], 1.2502904074, places=9)
        self.assertAlmostEqual(closed['prolate_2_to_1']['combined'], 0.4469501016, places=9)


class Vibration(unittest.TestCase):
    def test_fit_reproduces_the_conducting_sphere(self):
        statics = spheroid_statics(1.0, 1.0, 200)
        self.assertAlmostEqual(statics.charge, 4*pi, places=11)
        for x in (0.05, 0.3, 0.8556, 1.3, 3.0, 6.0):
            wave = m.Vibration(statics, x)
            gain, power = m.sphere_vibration_exact(x)
            # The two modules state the same sphere.
            self.assertAlmostEqual(gain, sphere.surface_gain(x, 'conductor'), places=12)
            self.assertAlmostEqual(power, sphere.radiated_power(1.0, 1.0, 1.0, x/1.0, 'conductor')
                                   / sphere.larmor_power(1.0, 1.0, 1.0, x/1.0), places=12)
            flux = wave.flux_coefficient()
            self.assertAlmostEqual(flux['coefficient']/gain, 1, places=10, msg=x)
            self.assertAlmostEqual(flux['at_rho'], 1.0, places=5)          # the equator
            powers = wave.powers()
            for value in (wave.far_power(), powers['radiated'], powers['mechanical']):
                self.assertAlmostEqual(value/power, 1, places=10, msg=x)
            # F = i Q^2 V x/(6 pi (1 - i x - x^2)) in these units, with Q = 4 pi.
            force = 1j*(4*pi)**2*x/(6*pi*(1-1j*x-x*x))
            self.assertLess(abs(powers['force']-force)/abs(force), 1e-9, x)
            self.assertLess(wave.residual, 1e-11)

    def test_sphere_gain_peaks_where_max_sphere_says(self):
        x = sqrt(sqrt(3)-1)
        peak = report()['closed_form']['sphere_vibration_largest_coefficient']
        self.assertAlmostEqual(peak, m.sphere_vibration_exact(x)[0], places=14)
        for other in (0.9*x, 1.1*x):
            self.assertLess(m.sphere_vibration_exact(other)[0], peak)
        self.assertAlmostEqual(peak, 1.4678898, places=6)

    def test_power_radiated_is_power_fed_in_on_spheroids(self):
        for axes in (PROLATE, OBLATE):
            statics = spheroid_statics(*axes)
            rigid = m.spheroid_reference(*axes)['translation']
            for k in (0.4, 1.5, 4.0):
                wave = m.Vibration(statics, k)
                powers, far = wave.powers(), wave.far_power()
                self.assertLess(abs(far-powers['mechanical'])/far, 1e-9, (axes, k))
                self.assertLess(abs(far-powers['radiated'])/far, 1e-9, (axes, k))
                self.assertLess(wave.residual, 1e-9)
            # Slow vibration: the Larmor power, and the flux of the carried static field.
            slow = m.Vibration(statics, 0.01)
            self.assertAlmostEqual(slow.far_power(), 1, delta=1e-3)
            self.assertAlmostEqual(slow.flux_coefficient()['coefficient']/rigid, 1, delta=1e-3)
            self.assertAlmostEqual(slow.larmor(), statics.charge**2*1e-4/(12*pi), places=15)

    def test_report_rows_for_the_sphere(self):
        rows = report()['fitted']['sphere_vibration']
        self.assertEqual([row['kR'] for row in rows], [0.3, 0.8556, 3.0])
        for row in rows:
            for key in ('flux_coefficient_deviation', 'radiated_power_deviation', 'surface_power_deviation',
                        'mechanical_power_deviation', 'boundary_residual'):
                self.assertLess(row[key], 1e-10, key)

    def test_refused_wavenumbers(self):
        statics = spheroid_statics(1.0, 1.0, 200)
        for bad in (0.0, -1.0, float('nan')):
            with self.assertRaises(ValueError):
                m.Vibration(statics, bad)


class Cones(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = report()
        cls.cones = cls.r['fitted']['cones']

    def test_fits_meet_their_boundary_conditions(self):
        self.assertEqual(set(self.cones), set(m.CONES))
        for name, row in self.cones.items():
            self.assertEqual(row['nodes'], m.CONE_NODES)
            self.assertLess(row['potential_residual'], 1e-7, name)
            self.assertLess(row['spin_residual'], 1e-4, name)
            self.assertLess(row['gauss_residual'], 1e-7, name)

    def test_capacitance_lies_between_inscribed_and_enclosing_spheres(self):
        # Capacitance grows with the body, and a sphere's is its radius.
        for name, shape in m.CONES.items():
            rho, z = m.cone_body(nodes=64, **shape).sample(2000)[:2]
            centre = (z.max()+z.min())/2
            distance = np.hypot(rho, z-centre)
            capacitance = self.cones[name]['capacitance_over_4_pi_eps0_radius']
            self.assertLess(distance.min(), capacitance, name)
            self.assertLess(capacitance, distance.max(), name)

    def test_field_peaks_at_the_apex_and_the_flux_beside_it(self):
        for name, row in self.cones.items():
            alpha, tip = radians(row['half_angle_degrees']), row['tip_radius']
            self.assertIs(row['peak_field_on_axis'], True)
            self.assertGreater(row['field_enhancement'], 5)
            # Translation and combined flux: on the tip cap, off the axis.
            for kind in ('translation', 'combined'):
                self.assertLess(row[kind]['at_rho'], tip*cos(alpha), (name, kind))
                self.assertGreater(row[kind]['at_rho'], 0.5*tip, (name, kind))
            # Spin flux: on the rounded base edge.
            self.assertGreater(row['spin']['at_rho'], 1-row['edge_radius'], name)
            self.assertGreaterEqual(row['combined']['coefficient'], row['translation']['coefficient'])
            self.assertLessEqual(row['combined']['coefficient'],
                                 hypot(row['translation']['coefficient'], row['spin']['coefficient']))
            self.assertLess(row['translation']['coefficient'], 1)

    def test_coefficients(self):
        expected = {'half_angle_30': (0.533135, 0.071312, 0.533221, 0.871050, 6.22282),
                    'half_angle_15': (0.622780, 0.033421, 0.622796, 1.133639, 9.33377),
                    'half_angle_30_sharper_tip': (0.531646, 0.028872, 0.531701, 0.871308, 9.77861)}
        for name, (translation, spin, combined, capacitance, enhancement) in expected.items():
            row = self.cones[name]
            self.assertAlmostEqual(row['translation']['coefficient'], translation, places=6)
            self.assertAlmostEqual(row['spin']['coefficient'], spin, places=6)
            self.assertAlmostEqual(row['combined']['coefficient'], combined, places=6)
            self.assertAlmostEqual(row['capacitance_over_4_pi_eps0_radius'], capacitance, places=6)
            self.assertAlmostEqual(row['field_enhancement'], enhancement, places=5)

    def test_a_sharper_tip_raises_the_field_and_barely_moves_the_translation_flux(self):
        blunt, sharp = self.cones['half_angle_30'], self.cones['half_angle_30_sharper_tip']
        self.assertGreater(sharp['field_enhancement']/blunt['field_enhancement'], 1.5)
        self.assertAlmostEqual(sharp['translation']['coefficient']/blunt['translation']['coefficient'], 1, delta=5e-3)
        # The rim hardly notices the tip, so its flux falls as the peak field squared rises.
        self.assertAlmostEqual(sharp['spin']['coefficient']/blunt['spin']['coefficient']
                               * (sharp['field_enhancement']/blunt['field_enhancement'])**2, 1, delta=1e-2)

    def test_more_nodes_change_nothing_that_is_quoted(self):
        finer = self.r['fitted']['finer_cones']
        self.assertEqual(set(finer), set(m.CONE_WAVENUMBERS))
        for name, row in finer.items():
            self.assertEqual(row['nodes'], m.FINER_NODES)
            for key in ('capacitance_deviation', 'field_enhancement_deviation', 'translation_deviation',
                        'combined_deviation'):
                self.assertLess(row[key], 5e-7, (name, key))
            self.assertLess(row['spin_deviation'], 5e-6, name)
        # And fewer nodes do: the same body at 600 nodes is visibly less converged.
        coarse = cone_statics(600).coefficients()
        row = self.cones['half_angle_30']
        change = abs(coarse['translation']['coefficient']/row['translation']['coefficient']-1)
        self.assertLess(change, 2e-5)
        self.assertGreater(change, finer['half_angle_30']['translation_deviation'])

    def test_cones_stay_below_the_sphere(self):
        fitted, closed = self.r['fitted'], self.r['closed_form']
        self.assertIs(fitted['cones_below_sphere'], True)
        scale = EPS0*SURFACE_FIELD_CEILING**2*SPEED_CEILING
        self.assertAlmostEqual(self.r['flux_scale_W_m2']/scale, 1, places=14)
        for name, row in self.cones.items():
            combined = row['combined']['coefficient']
            self.assertLess(combined, 0.63)
            self.assertAlmostEqual(row['combined_over_sphere'], combined/(sqrt(10)/3), places=13)
            self.assertAlmostEqual(row['flux_W_m2']/(combined*scale), 1, places=13)
            self.assertAlmostEqual(row['orders_below_claim'], log10(CLAIMED_PAIS_FLUX/row['flux_W_m2']), places=12)
            self.assertGreater(row['orders_below_claim'], closed['sphere']['orders_below_claim'])
        self.assertAlmostEqual(self.cones['half_angle_30']['orders_below_claim'], 18.326, places=3)
        self.assertAlmostEqual(self.cones['half_angle_15']['orders_below_claim'], 18.259, places=3)
        self.assertEqual(fitted['largest_cone_coefficient_rigid'],
                         max(row['combined']['coefficient'] for row in self.cones.values()))
        # The sphere, and the best a spheroid can do.
        self.assertAlmostEqual(closed['sphere']['orders_below_claim'], 18.030, places=3)
        self.assertAlmostEqual(closed['sphere']['flux_W_m2'], 9.3331e14, delta=1e10)
        self.assertAlmostEqual(closed['oblate_supremum_combined_coefficient'], sqrt(2), places=15)
        self.assertAlmostEqual(closed['oblate_supremum']['orders_below_claim'], 17.902, places=3)
        self.assertAlmostEqual(closed['oblate_supremum_over_sphere'], 3/sqrt(5), places=14)


class ConeVibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = report()
        cls.rows = cls.r['fitted']['cone_vibration']

    def test_slow_vibration_returns_the_rigid_limit(self):
        self.assertEqual(set(self.rows), set(m.CONE_WAVENUMBERS))
        for name, (slow, _) in self.rows.items():
            self.assertEqual(slow['wavenumber_times_base_radius'], 0.02)
            # What is left is the error of the fit: the true departure is of order (ka)^2 = 4e-4 times a number below one.
            self.assertAlmostEqual(slow['gain_over_rigid_limit'], 1, delta=2e-4, msg=name)
            self.assertAlmostEqual(slow['radiated_over_larmor'], 1, delta=2e-3, msg=name)
            self.assertLess(slow['power_balance_residual'], 1e-4)

    def test_largest_gain_found(self):
        for name, gain in (('half_angle_30', 1.1503), ('half_angle_15', 1.0723)):
            peak = self.rows[name][1]
            row = self.r['fitted']['cones'][name]
            self.assertEqual(peak['wavenumber_times_base_radius'], m.CONE_WAVENUMBERS[name][1])
            self.assertAlmostEqual(peak['gain_over_rigid_limit'], gain, places=3)
            self.assertAlmostEqual(peak['flux_coefficient'],
                                   peak['gain_over_rigid_limit']*row['translation']['coefficient'], places=13)
            self.assertLess(peak['power_balance_residual'], 1e-4)
            self.assertLess(peak['boundary_residual'], 1e-2)
            self.assertAlmostEqual(peak['surface_radiated_over_larmor']/peak['radiated_over_larmor'], 1, delta=1e-3)
            # Still on the tip cap.
            self.assertLess(peak['at_rho'], row['tip_radius']*cos(radians(row['half_angle_degrees'])))
            self.assertLess(peak['radiated_over_larmor'], 0.01)            # far past the dipole regime

    def test_no_solved_frequency_reaches_the_sphere(self):
        fitted, closed = self.r['fitted'], self.r['closed_form']
        largest = max(row['flux_coefficient'] for rows in self.rows.values() for row in rows)
        self.assertEqual(fitted['largest_cone_coefficient_any_frequency_solved'], largest)
        self.assertLess(largest, 0.67)
        self.assertAlmostEqual(largest, 0.66780, places=4)
        self.assertLess(largest, closed['sphere_combined_coefficient'])
        self.assertLess(largest, closed['sphere_vibration_largest_coefficient'])


class Scan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scan = json.loads((HERE/'max_cone_scan.json').read_text())
        cls.r = report()

    def test_shape_of_the_record(self):
        self.assertEqual(list(self.scan), list(m.SCAN))
        for name, block in self.scan.items():
            grid, row = m.SCAN[name], self.r['fitted']['cones'][name]
            self.assertEqual(block['nodes'], m.CONE_NODES)
            self.assertEqual([r['wavenumber_times_base_radius'] for r in block['rows']],
                             [grid['step']*i for i in range(1, grid['count']+1)])
            self.assertAlmostEqual(block['rigid_limit_coefficient']/row['translation']['coefficient'], 1, places=6)
            best = max(block['rows'], key=lambda r: r['flux_coefficient'])
            self.assertEqual(block['largest_flux_coefficient'], best['flux_coefficient'])
            self.assertEqual(block['largest_gain'], best['gain_over_rigid_limit'])
            self.assertEqual(block['largest_at_wavenumber_times_base_radius'], best['wavenumber_times_base_radius'])
            for r in block['rows']:
                self.assertAlmostEqual(r['gain_over_rigid_limit'],
                                       r['flux_coefficient']/block['rigid_limit_coefficient'], places=13)
                self.assertTrue(all(isfinite(v) and v > 0 for v in r.values()))

    def test_the_report_solves_where_the_scan_peaks(self):
        for name, block in self.scan.items():
            step, peak = m.SCAN[name]['step'], self.r['fitted']['cone_vibration'][name][1]
            self.assertLessEqual(abs(peak['wavenumber_times_base_radius']
                                     - block['largest_at_wavenumber_times_base_radius']), step)
            # The scan steps over the top of the peak, and the report solves at the top.
            self.assertGreater(peak['flux_coefficient'], block['largest_flux_coefficient'])
            self.assertLess(peak['flux_coefficient'], block['largest_flux_coefficient']*1.01)
            # It is the top: the scan's rows on either side of it are lower.
            rows = {r['wavenumber_times_base_radius']: r['flux_coefficient'] for r in block['rows']}
            at = block['largest_at_wavenumber_times_base_radius']
            self.assertLess(max(rows[at-step], rows[at+step]), rows[at])

    def test_tops_of_the_largest_peaks_are_resolved(self):
        for name, block in self.scan.items():
            self.assertEqual([top['around'] for top in block['tops']], list(m.SCAN_TOPS[name]))
            stored = {r['wavenumber_times_base_radius']: r for r in block['rows']}
            peak = self.r['fitted']['cone_vibration'][name][1]
            for top in block['tops']:
                rows = top['rows']
                self.assertEqual([r['wavenumber_times_base_radius'] for r in rows],
                                 [round(top['around']+0.05*i, 2) for i in range(-4, 5)])
                # The middle row is the scan's own point, bit for bit.
                self.assertEqual(rows[4]['flux_coefficient'], stored[top['around']]['flux_coefficient'])
                best = max(rows, key=lambda r: r['flux_coefficient'])
                self.assertEqual(top['largest_gain'], best['gain_over_rigid_limit'])
                self.assertEqual(top['largest_at_wavenumber_times_base_radius'], best['wavenumber_times_base_radius'])
                # The top lies inside the resolved window, not at its edge.
                self.assertNotIn(best['wavenumber_times_base_radius'],
                                 (rows[0]['wavenumber_times_base_radius'], rows[-1]['wavenumber_times_base_radius']))
                # The frequency the report solves does at least as well as every resolved row.
                self.assertGreater(peak['flux_coefficient'], top['largest_flux_coefficient'])
            # The report's frequency sits within one fine step of the best resolved row of the main peak.
            main = max(block['tops'], key=lambda top: top['largest_flux_coefficient'])
            self.assertLessEqual(abs(peak['wavenumber_times_base_radius']
                                     - main['largest_at_wavenumber_times_base_radius']), 0.05)
        # On the narrower cone the runner-up comes close, but stays below by more than the accuracy of the fit.
        runner, main = self.scan['half_angle_15']['tops']
        self.assertLess(runner['largest_gain'], main['largest_gain']-5e-4)
        self.assertGreater(runner['largest_gain'], main['largest_gain']-2e-3)

    def test_no_scanned_frequency_reaches_the_sphere(self):
        for name, largest in (('half_angle_30', 1.16), ('half_angle_15', 1.08)):
            block = self.scan[name]
            self.assertLess(block['largest_gain'], largest)
            self.assertLess(block['largest_flux_coefficient'], 0.67)
            # Past the largest peak the peaks only fall: the last quarter of the scan stays below it.
            tail = block['rows'][3*len(block['rows'])//4:]
            self.assertLess(max(r['gain_over_rigid_limit'] for r in tail), block['largest_gain']-0.02)

    def test_the_finer_body_agrees(self):
        for name, block in self.scan.items():
            finer = block['finer_body']
            self.assertEqual(finer['nodes'], m.FINER_NODES)
            self.assertAlmostEqual(finer['rigid_limit_coefficient']/block['rigid_limit_coefficient'], 1, places=6)
            for fine, coarse in zip(finer['rows'], self.r['fitted']['cone_vibration'][name]):
                self.assertEqual(fine['wavenumber_times_base_radius'], coarse['wavenumber_times_base_radius'])
                self.assertAlmostEqual(fine['flux_coefficient']/coarse['flux_coefficient'], 1, delta=1e-4)
                self.assertAlmostEqual(fine['radiated_over_larmor']/coarse['radiated_over_larmor'], 1, delta=2e-4)
                self.assertLess(fine['power_balance_residual'], 1e-4)
        # More nodes help the wider cone and not the narrower one: the fit to the
        # vibration drive does not converge steadily, which is why the two
        # bodies and the power balance, not a convergence rate, carry the accuracy.
        wide, narrow = self.scan['half_angle_30']['finer_body'], self.scan['half_angle_15']['finer_body']
        coarse = self.r['fitted']['cone_vibration']
        for fine, row in zip(wide['rows'], coarse['half_angle_30']):
            self.assertLess(fine['boundary_residual'], 0.1*row['boundary_residual'])
            self.assertLess(fine['power_balance_residual'], row['power_balance_residual'])
        for fine, row in zip(narrow['rows'], coarse['half_angle_15']):
            self.assertGreater(fine['boundary_residual'], row['boundary_residual'])
            self.assertLess(fine['boundary_residual'], 1e-2)

    def test_rows_are_reproduced(self):
        statics = cone_statics(m.CONE_NODES)
        block = self.scan['half_angle_30']
        self.assertAlmostEqual(statics.coefficients()['translation']['coefficient']
                               / block['rigid_limit_coefficient'], 1, places=9)
        for index in (5, 38):
            row = block['rows'][index]
            wave = m.Vibration(statics, row['wavenumber_times_base_radius'])
            self.assertAlmostEqual(wave.flux_coefficient()['coefficient']/row['flux_coefficient'], 1, places=7)
            self.assertAlmostEqual(wave.far_power()/row['radiated_over_larmor'], 1, places=7)


class Report(unittest.TestCase):
    def test_report_is_a_finite_receipt(self):
        r = report()
        self.assertIs(r['physical_success'], False)
        self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)
        self.assertEqual(r['surface_field_V_m'], SURFACE_FIELD_CEILING)
        self.assertEqual(r['speed_m_s'], SPEED_CEILING)
        self.assertEqual(r['fitted']['spheroid_nodes'], m.SPHEROID_NODES)
        self.assertEqual(r['fitted']['cone_nodes'], m.CONE_NODES)

    def test_tracked_receipt_is_this_report(self):
        name = 'omega/max_cone_results.json'
        tracked = json.loads((HERE/'max_cone_results.json').read_text())
        policy = verify_receipts.load_policy(announce=False)
        verify_receipts.compare(tracked, report(), name, policy)
        # The closed forms carry no declared tolerance; only the fitted block does.
        self.assertEqual(verify_receipts.declared_tolerance(f'{name}.closed_form.sphere.flux_W_m2', policy),
                         verify_receipts.RELATIVE_TOLERANCE)
        self.assertGreater(verify_receipts.declared_tolerance(
            f'{name}.fitted.cones.half_angle_30.translation.coefficient', policy),
            verify_receipts.RELATIVE_TOLERANCE)
        self.assertEqual(verify_receipts.MODULE_RECEIPTS['omega.max_cone'], name)


if __name__ == '__main__':
    unittest.main()
