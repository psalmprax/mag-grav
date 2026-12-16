"""Prescribed Alcubierre metric, flat spatial slice, unit lapse.
No dynamical source, acceleration, ADM energy, or physical drive is inferred.
R inner radius, d wall thickness; compact C2 quintic profile.
"""
from math import factorial, isfinite, pi
from scipy.constants import c, G
from scipy.integrate import quad
import unittest

def radial_integral(R,d):
    if not all(map(isfinite,(R,d))) or R<=0 or d<=0: raise ValueError('positive finite radius and thickness required')
    a=[900*factorial(4+n)*factorial(4)/factorial(9+n) for n in range(3)]
    return (R*R*a[0]+2*R*d*a[1]+d*d*a[2])/d

def eulerian_energy(R,d,v):
    if not isfinite(v): raise ValueError('finite speed required')
    return -c*c*v*v/(12*G)*radial_integral(R,d)

class Tests(unittest.TestCase):
    def test_quadrature(self):
        for R,d in ((2,.5),(1,3),(.001,.0002)):
            numerical=quad(lambda u: (R+d*u)**2*900*u**4*(1-u)**4/d,0,1)[0]
            self.assertAlmostEqual(radial_integral(R,d)/numerical,1,places=13)
    def test_sign_and_speed(self):
        self.assertEqual(eulerian_energy(2,.5,0),0)
        self.assertLess(eulerian_energy(2,.5,1),0)
        self.assertEqual(eulerian_energy(2,.5,-2),4*eulerian_energy(2,.5,1))
    def test_scale(self):
        self.assertAlmostEqual(eulerian_energy(4,1,100)/eulerian_energy(2,.5,100),2)
    def test_invalid(self):
        for args in ((0,1,1),(1,-1,1),(1,1,float('nan'))):
            with self.assertRaises(ValueError): eulerian_energy(*args)
