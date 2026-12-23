"""Cross-check the analytic envelope against optimization, plus artifact controls."""
from itertools import combinations
from fractions import Fraction
import unittest
import numpy as np
from scipy.optimize import linprog
from omega.drive_off_calibration import (
    design, gap, compatible, frontier, verify_calibration, force_controls, RATES, NOISE)


class CalibrationTests(unittest.TestCase):
    def test_linear_program(self):
        # Independent LP minimizes the slow-minus-fast signed difference subject
        # to a feasible shared initial reading and both pump-energy bounds.
        rng = np.random.default_rng(34915)
        for _ in range(45):
            t = int(rng.integers(25, 501))
            jitter = rng.uniform(0, 15)
            amplitude = rng.uniform(.001, .06)
            radius = rng.uniform(.0001, .2)
            bounds = [(4*(1-amplitude)**2, 4*(1+amplitude)**2)]*2+[(None, None)]
            differences = []
            for u, v in combinations(RATES, 2):
                result = linprog([np.exp(-.004*u*(t+jitter)), -np.exp(-.004*v*(t-jitter)), 0],
                                 A_ub=[[1, 0, -1], [-1, 0, 1], [0, 1, -1], [0, -1, 1]],
                                 b_ub=[radius]*4, bounds=bounds)
                self.assertTrue(result.success)
                differences.append(result.fun-2*NOISE)
            self.assertAlmostEqual(gap(t, amplitude, jitter, radius), min(differences), places=9)

    def test_precision_threshold(self):
        self.assertEqual(frontier(0.), 'unneeded')
        self.assertTrue(.00449 < frontier(.02) < .00450)
        self.assertIsNone(frontier(.05))
        self.assertFalse(design(.02)['separated'])
        self.assertFalse(design(.02, .005)['separated'])
        best = design(.02, .001)
        self.assertEqual(best['delay'], 285)
        self.assertEqual(verify_calibration(best, .02), 5049)

    def test_invalid_or_incompatible(self):
        for kwargs in (dict(initial=4.), dict(radius=.001), dict(initial=4., radius=-1),
                       dict(noise=float('nan')), dict(jitter=500)):
            with self.assertRaises(ValueError):
                compatible(285, .02, 1., **kwargs)
        self.assertEqual(compatible(285, .02, 1., initial=10., radius=.001), [])
        self.assertEqual(compatible(285, .02, 99.), [])
        with self.assertRaises(ValueError):
            gap(5, .01, 5.)

    def test_momentum(self):
        results = force_controls()
        self.assertFalse(results['physical_success'])
        self.assertEqual(results['compensated'], results['zero'])
        self.assertGreater(Fraction(results['injection']['differential_uN'][0]), 0)
