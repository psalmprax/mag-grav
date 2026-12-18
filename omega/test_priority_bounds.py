import json
import unittest
from math import isfinite, pi, sqrt

from omega import priority_bounds as b
from omega.r34 import radiation


class PriorityBounds(unittest.TestCase):
    def test_schwinger_field_and_vacuum_response(self):
        self.assertAlmostEqual(b.schwinger_field()/1.3233e18, 1, places=4)
        field = b.SURFACE_FIELD_CEILING
        ratio = field/b.schwinger_field()
        self.assertAlmostEqual(b.vacuum_nonlinearity(field)/(b.ALPHA/(45*pi)*ratio**2), 1, places=12)
        # Quartic over quadratic Lagrangian term: doubling the field quadruples it.
        self.assertAlmostEqual(b.vacuum_nonlinearity(2*field)/b.vacuum_nonlinearity(field), 4, places=12)
        self.assertAlmostEqual(1/b.ALPHA, 137.036, places=3)
        # The weak-field expansion is not extrapolated to the critical field.
        for bad in (b.schwinger_field(), 0.02*b.schwinger_field(), 0, -1, float('inf'), float('nan'), True):
            with self.assertRaises(ValueError):
                b.vacuum_nonlinearity(bad)

    def test_flux_scales(self):
        field, speed = 3e9, 250.0
        convective = b.surface_flux_scale(field, speed)
        # Recompute from the fields: E = sigma/eps0, tangential jump mu0 sigma v, S = E B/mu0.
        sigma, mu0 = b.EPS0*field, 1/(b.EPS0*b.C**2)
        self.assertAlmostEqual(convective/((sigma/b.EPS0)*(mu0*sigma*speed)/mu0), 1, places=12)
        # Sheet radiation: E = mu0 c K/2 to each side, S = E^2/(mu0 c).
        radiated = (mu0*b.C*sigma*speed/2)**2/(mu0*b.C)
        self.assertAlmostEqual(b.sheet_radiation_flux(field, speed)/radiated, 1, places=12)
        # The sheet's radiated intensity is the convected scale times exactly v/4c.
        self.assertAlmostEqual(b.sheet_radiation_flux(field, speed)/convective, speed/(4*b.C), places=18)
        self.assertAlmostEqual(b.surface_flux_scale(field, 2*speed)/convective, 2, places=12)
        self.assertAlmostEqual(b.sheet_radiation_flux(field, 2*speed)/b.sheet_radiation_flux(field, speed), 4, places=12)
        for function in (b.surface_flux_scale, b.sheet_radiation_flux):
            for bad in ((field, b.C), (field, 2*b.C), (0, speed), (field, 0), (-field, speed),
                        (float('nan'), speed), (field, float('inf')), (True, speed)):
                with self.assertRaises(ValueError):
                    function(*bad)

    def test_claim_exceeds_the_surface_scale(self):
        r = b.report()
        self.assertGreater(r['surface_flux_scale_W_m2'], r['sheet_radiated_flux_W_m2'])
        self.assertAlmostEqual(r['claim_over_surface_scale']*r['surface_flux_scale_W_m2']/b.CLAIMED_PAIS_FLUX, 1, places=12)
        # The decision is insensitive to the assumed field and speed: a further
        # factor of a thousand in each still leaves the claim nine orders above.
        extreme = b.surface_flux_scale(1e3*b.SURFACE_FIELD_CEILING, 1e3*b.SPEED_CEILING)
        self.assertGreater(b.CLAIMED_PAIS_FLUX/extreme, 1e9)

    def test_scale_is_not_a_ceiling(self):
        # The exact sphere solution exceeds the scale by a bounded factor at the
        # surface and has no such bound at an interior focus. Both are recorded
        # so this module cannot again be read as giving an upper limit.
        from omega import max_sphere
        for model, low, high in (('bound', 1.21, 1.22), ('conductor', 1.46, 1.47)):
            gain, _ = max_sphere.surface_gain_maximum(model)
            self.assertGreater(gain, low)
            self.assertLess(gain, high)
        self.assertGreater(max_sphere.sheet_ratio(1.5), 3.9)
        self.assertGreater(max_sphere.sheet_ratio(40.0, 'conductor'), 3.9)
        scale = b.surface_flux_scale()
        self.assertGreater(max_sphere.focus_flux(1.0, 1e12), scale)
        self.assertLess(max_sphere.focus_flux(0.1, 1e9), scale)

    def test_planck_force_is_the_only_scale(self):
        force = b.planck_force()
        self.assertAlmostEqual(force/1.2103e44, 1, places=4)
        # Planck energy over Planck length. Planck's constant cancels, which is
        # the point: c and G alone fix the scale.
        mass, length = sqrt(b.HBAR*b.C/b.G_NEWTON), sqrt(b.HBAR*b.G_NEWTON/b.C**3)
        self.assertAlmostEqual(mass*b.C**2/length/force, 1, places=12)
        self.assertAlmostEqual(b.planck_force(1/4)/force, 1/4, places=15)
        self.assertAlmostEqual(b.planck_force(1/(8*pi))*8*pi/force, 1, places=12)
        for bad in (0, -1, float('inf'), False):
            with self.assertRaises(ValueError):
                b.planck_force(bad)

    def test_collectors(self):
        flux = b.isotropic_flux(b.COSMIC_RAY_ENERGY_DENSITY)
        self.assertAlmostEqual(flux/(b.COSMIC_RAY_ENERGY_DENSITY*b.C/4), 1, places=15)
        area = b.collector_area(b.MORAY_CLAIMED_POWER, flux)
        self.assertAlmostEqual(area*flux/b.MORAY_CLAIMED_POWER, 1, places=12)
        # A bench device is far below either area; the cosmic-ray figure is
        # larger than a thousand square kilometres.
        self.assertGreater(area, 1e9)
        self.assertGreater(b.collector_area(b.MORAY_CLAIMED_POWER, b.SOLAR_CONSTANT), 30)
        for bad in ((0, 1), (1, 0), (-1, 1), (1, float('nan'))):
            with self.assertRaises(ValueError):
                b.collector_area(*bad)
        with self.assertRaises(ValueError):
            b.isotropic_flux(0)

    def test_photon_recoil(self):
        # Absorption agrees with the R34 optical control; reflection doubles it.
        self.assertEqual(b.photon_recoil(1, 0), radiation(1, 1)['external_force_N'])
        self.assertAlmostEqual(b.photon_recoil(1e-3)/b.photon_recoil(1e-3, 0), 2, places=15)
        self.assertLess(b.report()['probe_recoil_over_1mg_weight'], 1e-6)
        for bad in ((0, 1), (1, -0.1), (1, 1.1), (1, True), (float('inf'), 1)):
            with self.assertRaises(ValueError):
                b.photon_recoil(*bad)

    def test_rayleigh_benard_thresholds(self):
        self.assertAlmostEqual(b.rayleigh_free_free(), 657.5113645, places=6)
        rayleigh, wavenumber = b.rayleigh_rigid_rigid()
        # Reid and Harris 1958; Chandrasekhar 1961, section 15: 1707.762 at 3.117.
        self.assertAlmostEqual(rayleigh, 1707.762, places=3)
        self.assertAlmostEqual(wavenumber, 3.117, places=2)
        # It is a minimum over wavenumber and a genuine zero of the determinant.
        for shift in (-0.05, 0.05):
            self.assertGreater(b._lowest_rigid_rayleigh(wavenumber+shift), rayleigh)
        self.assertLess(b._rigid_determinant(rayleigh*(1-1e-6), wavenumber)
                        * b._rigid_determinant(rayleigh*(1+1e-6), wavenumber), 0)
        # Rigid plates stabilise the layer relative to stress-free ones.
        self.assertGreater(rayleigh, b.rayleigh_free_free())
        # The search window does not decide the answer.
        again, _ = b.rayleigh_rigid_rigid(2.9, 3.3)
        self.assertAlmostEqual(again/rayleigh, 1, places=10)
        with self.assertRaises(ValueError):
            b.rayleigh_rigid_rigid(3.3, 2.9)
        with self.assertRaises(ArithmeticError):
            b._lowest_rigid_rayleigh(wavenumber, start=1800.0, limit=1900.0)

    def test_report_is_a_finite_receipt(self):
        r = b.report()
        self.assertIs(r['physical_success'], False)
        self.assertTrue(all(isfinite(v) for v in r.values()))
        self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)
        self.assertLess(r['surface_field_over_schwinger'], 1e-7)
        self.assertLess(r['vacuum_nonlinearity_at_ceiling'], 1e-18)


if __name__ == '__main__':
    unittest.main()
