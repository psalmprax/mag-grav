import unittest
from omega.core import *


class TestOmega(unittest.TestCase):
    def setUp(self): self.m=Mission(100,60,1e6)

    def test_registry(self):
        self.assertEqual(len(REGISTRY),20)
        self.assertEqual(len(set(x.id for x in REGISTRY)),20)
        self.assertEqual(len(EVIDENCE),4)

    def test_inverse(self):
        r=inverse(self.m,1.792186731e-19)
        self.assertAlmostEqual(r['target_N'],981)
        self.assertAlmostEqual(r['required_N_per_W'],.05886)
        self.assertLess(r['fraction_of_target'],1e-16)
        self.assertIsNone(inverse(self.m,0)['required_power_W'])
        self.assertIsNone(inverse(Mission(1,1,0),1)['required_N_per_W'])

    def test_gravity(self):
        a=gravity_baseline(self.m)
        self.assertAlmostEqual(a['local_g'],9.820250487,places=8)
        self.assertAlmostEqual(a['tidal_difference_m_s2']/(2*a['local_g']/EARTH_R),1,places=6)
        self.assertAlmostEqual(a['added_rest_mass_kg']*C*C,1e6)
        self.assertAlmostEqual(a['external_point_mass_required_kg']*G,9.81)

    def test_gradient(self):
        a=diamagnetic_gradient(Mission(1,1,1),9780,-1.7e-4,1)
        self.assertAlmostEqual(a,709.20012718,places=7)
        self.assertAlmostEqual(diamagnetic_gradient(self.m,9780,-1.7e-4,1)/a,100)

    def test_radial(self):
        rows=radial_candidates(1.01,1,4)
        self.assertFalse(rows[0]['radial_minimum'])
        self.assertTrue(all(x['radial_minimum'] for x in rows[1:]))
        for x in rows:
            r=1.01; n=x['n']; a=x['coupling']; b=x['bias']
            self.assertAlmostEqual(1/r**2-n*a/r**(n+1),0)
            self.assertAlmostEqual(a/r**n+4*(1-b),0)

    def test_scope(self):
        self.assertEqual(microscope_screen(1,'unknown'),'not_applicable')
        self.assertEqual(microscope_screen(0,'MICROSCOPE-TiPt-tested'),'not_excluded')
        self.assertEqual(microscope_screen(1e-6,'MICROSCOPE-TiPt-tested'),'outside_screen')

    def test_ledger(self):
        a=ledger(2,5,2,1,(1,0,0),(2,0,0),(1,0,0),1e-9,1e-9)
        self.assertTrue(a['consistent'])
        self.assertFalse(ledger(2,5,2,1,(1,0,0),(0,0,0),(0,0,0),1e-9,1e-9)['consistent'])
        self.assertFalse(ledger(4,5,2,1,(0,0,0),(0,0,0),(0,0,0),1e-9,1e-9)['consistent'])

    def test_thermal(self):
        self.assertEqual(thermal_step(300,300,10,5,0,2),304)
        a=thermal_step(300,300,10,5,2,100)
        self.assertAlmostEqual(a,305)
        b=thermal_step(300,300,10,5,2,1)
        self.assertAlmostEqual(thermal_step(b,300,10,5,2,1),thermal_step(300,300,10,5,2,2))

    def test_gate(self):
        for x in REGISTRY: self.assertFalse(screen_candidate(x.id,self.m,1e9)['physical_success'])
        self.assertEqual(screen_candidate('CTRL1',self.m,1e9)['status'],'excluded_by_mission')
        self.assertEqual(screen_candidate('AG03',self.m,1e9)['status'],'needs_external_coupling')
        self.assertEqual(screen_candidate('AG12',self.m)['status'],'unquantified')
        self.assertEqual(screen_candidate('AG01',self.m,1e-19)['status'],'insufficient_in_declared_model')
        self.assertEqual(screen_candidate('AG01',self.m,1e9)['status'],'conditional_target_only')

    def test_invalid(self):
        for call in (lambda:Mission(0,1,1),lambda:inverse(self.m,-1),lambda:gravity_baseline(self.m,EARTH_R),lambda:radial_candidates(1,1,1,17),lambda:thermal_step(300,300,1,1,-1,1),lambda:screen_candidate('fake',self.m),lambda:diamagnetic_gradient(self.m,1,1,1)):
            with self.assertRaises(ValueError): call()

    def test_report(self):
        import json
        r=report(); self.assertEqual(len(r['registry']),20)
        self.assertEqual(len(r['radial_candidates']),16)
        self.assertTrue(json.dumps(r,allow_nan=False))
