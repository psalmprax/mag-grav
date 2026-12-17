import unittest
from omega.discovery import *


class TestDiscovery(unittest.TestCase):
    def test_replication(self):
        a=Observation('a','1',1,1,.1,.1); b=Observation('b','2',1,1.1,.1,.1)
        r=replication([a,b]); self.assertTrue(r['positive_residual']); self.assertFalse(r['physical_success'])
        self.assertFalse(replication([a,Observation('b','3',1,-1,.1,.1)])['consistent'])
        self.assertFalse(replication([a,Observation('b','4',1,.2,.3,.1)])['positive_residual'])
        with self.assertRaises(ValueError): replication([a,a])

    def test_held_out(self):
        a=[Observation('a',str(r),r,4/r**2,1e-7,1e-7) for r in (1,2)]
        b=[Observation('b','3',3,4/9,1e-7,1e-7)]
        self.assertEqual([x['n'] for x in fit_power_laws(a,b) if x['held_out_consistent']],[2])
        bad=[Observation('b','3',3,1,1e-7,1e-7)]
        self.assertFalse(any(x['held_out_consistent'] for x in fit_power_laws(a,bad)))
        with self.assertRaises(ValueError): fit_power_laws(a,[Observation('a','3',3,4/9,1e-7,1e-7)])

    def test_yukawa(self):
        from math import exp
        a=yukawa_strength(1,10,2,2)
        self.assertAlmostEqual(a*G*10/4*exp(-1)*2,1)
        with self.assertRaises(ValueError): yukawa_strength(1,1,1000,1)

    def test_legacy_controls(self):
        a=legacy_controls()
        self.assertTrue(0<a['ground_force_N']<a['ideal_force_N'])
        self.assertGreater(a['RLC_N_per_W'],a['RL_N_per_W'])
        self.assertEqual(a['abstract_charge_lower'],'3/4')
        self.assertEqual(a['abstract_charge_upper'],'1')
