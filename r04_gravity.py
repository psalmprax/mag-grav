"""Standard-GR spherical vacuum exterior benchmark (not a general field solver).
Assumes zero cosmological constant, spherical symmetry, vacuum and fixed ADM mass.
Does not predict the passive gravitational response in Earth's external field.
"""
import math
import unittest
from r01_consistency import C
G_NEWTON=6.67430e-11

def exterior(mass,radius,source_radius):
    if not all(map(math.isfinite,(mass,radius,source_radius))) or mass<0 or source_radius<=0 or radius<=source_radius: raise ValueError('outside source required')
    rs=2*G_NEWTON*mass/C**2
    if radius<=rs: raise ValueError('static exterior observer required')
    f=1-rs/radius
    return {'compactness':rs/radius,'lapse':math.sqrt(f),'proper_acceleration_m_s2':G_NEWTON*mass/(radius**2*math.sqrt(f)), 'kretschmann_m4':12*rs**2/radius**6}

class Tests(unittest.TestCase):
    def test_radius_redistribution(self):
        self.assertEqual(exterior(1500,5,1),exterior(1500,5,2))
    def test_flat(self):
        r=exterior(0,5,1); self.assertEqual(r['lapse'],1); self.assertEqual(r['proper_acceleration_m_s2'],0); self.assertEqual(r['kretschmann_m4'],0)
    def test_weak_field(self):
        self.assertAlmostEqual(exterior(1500,5,1)['proper_acceleration_m_s2'],G_NEWTON*1500/25,places=20)
    def test_strong_field(self):
        m=1e30; rs=2*G_NEWTON*m/C**2; r=exterior(m,2*rs,rs); self.assertAlmostEqual(r['lapse'],math.sqrt(.5)); self.assertAlmostEqual(r['proper_acceleration_m_s2']/(G_NEWTON*m/(2*rs)**2),math.sqrt(2))
    def test_invalid(self):
        for args in ((1,1,2),(-1,5,1),(1e30,100,10)):
            with self.assertRaises(ValueError): exterior(*args)
