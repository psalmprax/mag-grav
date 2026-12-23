from itertools import product
from math import exp
import unittest
from omega.drive_off_calibration import gap, RATES, NOISE
from omega.joint_calibration import separate, decode, design, counterexample


class Joint(unittest.TestCase):
    def test_existing_limit(self):
        for t, r in product((100, 200, 285, 400), (.001, .005)):
            self.assertAlmostEqual(separate([t], initial=r)['margin'],
                                   gap(t, .02, reference=r), places=8)
        self.assertTrue(separate([285])['separated'])
        self.assertFalse(separate([285], bias=.005)['separated'])

    def test_shared_bias_and_edges(self):
        times = (125, 285)
        for rate, sign in product(RATES, (-1, 1)):
            e = 4*(1+sign*.02)**2
            off = sign*.001
            readings = [e+off-sign*.001]+[e*exp(-.004*rate*(t+sign*5))+off+sign*NOISE for t in times]
            self.assertIn(rate, decode(times, readings, bias=.001))
        self.assertEqual(decode(times, [4, 9, 0], bias=.001), [])

    def test_adversarial_witness(self):
        r = separate([285], bias=.005)
        self.assertEqual(len(counterexample(r, bias=.005)['rates']), 2)
        self.assertIsNone(counterexample(separate([285])))
        e, h, diff = r['worst']['minimizing']
        i, j = r['worst']['rates']
        a = (e+h)/2
        b = (e*exp(-.004*i*290)+h*exp(-.004*j*280))/2
        self.assertTrue({i, j} <= set(decode([285], [a, b], bias=.005)))

    def test_scheduling(self):
        r = design([125, 285, 405])
        self.assertEqual(r['times'], [285])
        self.assertEqual(r['cost'], 2)
        self.assertFalse(design([125, 285], noise=1.)['separated'])
        for bad in (dict(drift=-1), dict(noise=float('nan')), dict(jitter=285)):
            with self.assertRaises(ValueError):
                separate([285], **bad)
