import cmath
from math import pi
import unittest

from omega.r34 import (normal_form, oscillator, shapes, material, budget, winding,
                       phase_counterexample, phase_fit, read)
from omega.sparse_terms import discover


class Discovery(unittest.TestCase):
    def test_interaction_and_missing_cubic(self):
        fit, = normal_form()
        self.assertEqual(fit['terms'], ((0, 1), (0, 0, 0)))
        self.assertEqual(fit['coefficients'], (1, -1))
        self.assertTrue(fit['passes'])

    def test_unit_filter_and_holdout_failure(self):
        train = [(1, 2), (2, 4), (3, 6), (4, 8)]
        length, time = (0, 1, 0), (0, 0, 1)
        self.assertFalse(discover([length], time, train, [(5, 10)]))
        fit, = discover([length], length, train, [(5, 11)])
        self.assertFalse(fit['passes'])
        self.assertEqual(fit['coefficients'], (2,))
        self.assertTrue(discover([length], length, train, [(5, 11)], 1)[0]['passes'])
        with self.assertRaises(ValueError):
            discover([length], length, train, [(1, 3)])

    def test_null_and_ambiguous(self):
        d = (0, 1, 0)
        self.assertEqual(discover([d], d, [(1, 0)], [(2, 0)])[0]['terms'], ())
        fits = discover([d, d], d, [(1, 1, 2), (2, 2, 4)], [(2, 3, 4)])
        self.assertEqual(len(fits), 2)
        self.assertEqual(sum(f['passes'] for f in fits), 1)

    def test_gain_regimes(self):
        for gain in (-.5, 0, .5, 1, 10):
            result = oscillator(gain, 1)
            self.assertEqual(result['oscillatory'], abs(gain)<1)
            self.assertLess(result['position_error'], 1e-9)
            self.assertLess(abs(result['energy_residual']), 1e-8)
            self.assertGreaterEqual(gain*result['pump_work'], 0)
        self.assertGreater(oscillator(10, 1, steps=256)['position_error'],
                           100*oscillator(10, 1)['position_error'])

    def test_geometry(self):
        rows = shapes()
        self.assertEqual(max(rows, key=lambda x:x['force_N'][0])['z_offset_m'], 1)
        self.assertAlmostEqual(rows[-1]['force_N'][0]*1e11, 6.6743*(1/4+1/16))

    def test_material(self):
        r = material()
        self.assertAlmostEqual(r['inferred_modulus_Pa']/1e9, 24.568)
        self.assertAlmostEqual(r['predicted_Hz'], read('r25_material_spectrum')['reference']['base']['frequencyHz'])

    def test_packet(self):
        ideal = budget(1, 1, 0, 0)
        self.assertAlmostEqual(ideal['efficiency'], read('r32_adaptive_network')['coherent']['fine']['efficiency'])
        for recovery in (0, .5, 1):
            r = budget(1, .9, .2, recovery)
            self.assertLess(abs(r['residual_J']), 1e-10)
            self.assertLess(r['efficiency'], ideal['efficiency'])
        with self.assertRaises(ValueError):
            budget(1, 1, 0, 1.01)

    def test_phase(self):
        pair = phase_counterexample()
        self.assertAlmostEqual(pair['squared_drive_order'], .5)
        self.assertGreater(pair['first']['efficiency']-pair['second']['efficiency'], .75)
        fit = phase_fit()
        self.assertLess(fit['signed_error'], fit['even_only_error']/5)
        self.assertGreater(fit['signed_error'], .05)

    def test_quantized_phase(self):
        for n in range(-3,4):
            self.assertEqual(winding([cmath.exp(2j*pi*i*n/16) for i in range(16)]), n)
        for points in ([1, -1, 1j], [1, 0, 1j]):
            with self.assertRaises(ValueError):
                winding(points)

    def test_observational_splits(self):
        a, b = read('sparc'), read('r19_constrained')
        ids = [g for split in a['split'].values() for g in split['ids']]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertEqual(len(ids), a['filteredGalaxies'])
        for k, split in b['split'].items():
            self.assertEqual(split['rows'], a['split'][k]['rows'])
        self.assertEqual(b['generated'], b['admitted']+b['rejected'])
        self.assertFalse(read('r18_transfer')['physicalSuccess'])

    def test_external_light_control(self):
        from omega.r34 import radiation
        r = radiation(1, 2)
        self.assertAlmostEqual(r['external_force_N']*299792458, 1)
        self.assertAlmostEqual(r['stored_mass_equivalent_kg']*299792458**2, 2)
        with self.assertRaises(ValueError):
            radiation(-1, 2)
