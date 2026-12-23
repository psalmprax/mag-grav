from fractions import Fraction as Q
import unittest
from metrology.weight_screen import fixture, screen


class WeightTests(unittest.TestCase):
    def test_control_and_injections(self):
        for s in (0, 100, 9810000, 9811000):
            r = screen(**fixture(s))
            lo, hi = map(Q, r['differential_uN'])
            self.assertTrue(lo <= s <= hi)
            self.assertFalse(r['physical_success'])
            self.assertEqual(r['status'], 'below_weight_under_bounds' if s < 9810000 else
                             'overlaps_weight' if s == 9810000 else 'above_weight_requires_investigation')

    def test_impulse(self):
        d = fixture(100)
        for i, e in enumerate(d['active']['endpoints']):
            e['momentum_Ns'] = str(Q(e['momentum_Ns'])-Q(i, 10000))
        self.assertEqual(screen(**d)['differential_uN'], screen(**fixture())['differential_uN'])

    def test_drift_and_missing_bound(self):
        data = fixture()
        data['blank'] = fixture(100)['active']
        self.assertEqual(screen(**data)['status'], 'blank_inconsistent')
        del data['active']['channels']['drift']
        with self.assertRaises(ValueError):
            screen(**data)

    def test_mismatch(self):
        d = fixture()
        d['active']['windows'][0]['background_N'] = '-10'
        with self.assertRaises(ValueError):
            screen(**d)
        with self.assertRaises(ValueError):
            screen(**dict(fixture(), mass_kg=0))
