"""MAG-GRAV R0.1: algebraic consistency checks, NOT a gravity model validated by data.
Run: python r01_consistency.py
Dependencies: Python standard library only.
"""
from fractions import Fraction as Q
import unittest
import math

C = 299_792_458
G = Q('9.81')

def gravity_cycle(mass, height, beta, internal_energy=0):
    """Reversible quasistatic cycle: positive work enters apparatus.
    beta is a stipulated fractional reduction in passive weight, not a measured coupling.
    Height measured from the low switching point. Internal energy offset defined there.
    """
    m, h, b, d = map(Q, (mass, height, beta, internal_energy))
    if m <= 0 or h < 0 or not 0 <= b <= 1:
        raise ValueError('Require positive mass, nonnegative height and beta in [0,1]')
    w = m * G * h
    return (d, (1-b)*w, b*w-d, -w)

def invariant_mass(energy_j, momentum):
    """Complete-system invariant mass from energy and 3-momentum (SI)."""
    if not math.isfinite(energy_j) or energy_j < 0 or len(momentum)!=3 or not all(map(math.isfinite,momentum)):
        raise ValueError('Invalid four-momentum')
    p = math.hypot(*momentum)
    if energy_j < C*p:
        raise ValueError('Spacelike four-momentum outside model')
    return math.sqrt((energy_j-C*p)*(energy_j+C*p))/C**2

def field_energy(B, volume):
    """Vacuum magnetic energy; does not describe material binding energy."""
    if volume < 0:
        raise ValueError('Negative volume')
    mu0=1.25663706212e-6
    return B**2*volume/(2*mu0)

class Checks(unittest.TestCase):
    def test_energy_cycle(self):
        for m in (1,1500):
            for h in (0,1,1000):
                for b in map(Q,('0','0.000001','0.1','0.99','1')):
                    for d in (-100,0,100):
                        self.assertEqual(sum(gravity_cycle(m,h,b,d)),0)
    def test_switch_cost_difference(self):
        self.assertEqual(gravity_cycle(1500,1000,Q('.99'))[2],Q(14567850))
    def test_no_reduction_at_zero_beta(self):
        self.assertEqual(gravity_cycle(1,1,0),(0,G,0,-G))
    def test_full_compensation(self):
        self.assertEqual(gravity_cycle(1,1,1),(0,0,G,-G))
    def test_invalid_cycle(self):
        for args in ((0,1,0),(1,-1,0),(1,1,-1),(1,1,2)):
            with self.assertRaises(ValueError): gravity_cycle(*args)
    def test_rest_mass(self):
        self.assertAlmostEqual(invariant_mass(1500*C**2,(0,0,0)),1500)
    def test_boosted_mass(self):
        m=1500; v=.6*C; gamma=1/math.sqrt(1-.6**2)
        self.assertAlmostEqual(invariant_mass(gamma*m*C**2,(gamma*m*v,0,0)),m)
    def test_spacelike_rejected(self):
        with self.assertRaises(ValueError): invariant_mass(1,(1,0,0))
    def test_internal_redistribution(self):
        # Partition same total rest energy between components; total momentum remains zero.
        e=1500*C**2
        for f in (0,.1,.5,1):
            self.assertAlmostEqual(invariant_mass(e*f+e*(1-f),(0,0,0)),1500)
    def test_field_energy(self):
        self.assertAlmostEqual(field_energy(10,1)/C**2,4.4270939e-10,places=16)

if __name__=='__main__':
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    print('\nHypothetical 1500 kg, 99% compensation, 1000 m cycle (J):',tuple(map(float,gravity_cycle(1500,1000,Q('.99')))))
    print('10 T vacuum field, 1 m^3 (J):',field_energy(10,1))
    print('Field mass equivalent (kg):',field_energy(10,1)/C**2)
    raise SystemExit(not result.wasSuccessful())
