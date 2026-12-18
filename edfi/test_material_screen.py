import unittest
from math import pi, exp
from dataclasses import replace
from edfi.material_screen import *


class TestMaterialScreen(unittest.TestCase):
    def test_vacuum(self):
        v=Material('vac',1,0,1,1,1)
        r=response([(v,.01)],100,1000)
        self.assertAlmostEqual(r.transmission,exp(-1))
        self.assertAlmostEqual(r.reflection,0)
        self.assertEqual(r.absorbed,0)

    def test_anisotropic_static_slab(self):
        import cmath
        m=Material('test',1,0,2,8,1); d=.01; k=100
        q=k*(m.mu_x/m.mu_z)**.5; Y=q/m.mu_x
        expected=1/(cmath.cosh(q*d)+(Y/k+k/Y)*cmath.sinh(q*d)/2)
        self.assertAlmostEqual(response([(m,d)],k,0).transmission,expected)

    def test_matched(self):
        for r in benchmark().values(): self.assertAlmostEqual(r.mass,7.765)
        for m in (BI,GRAPHITE_Z,COMPOSITE,MAG,NIZN,MNZN):
            self.assertAlmostEqual(sum(d for _,d in matched((m,))),.0015)

    def test_ablation(self):
        s=matched((BI,)); a=ablate(s,'Bi','magnetic'); b=ablate(s,'Bi','conductive')
        self.assertEqual([d for _,d in s],[d for _,d in a])
        self.assertAlmostEqual(response(s,100,1000).mass,response(b,100,1000).mass)
        self.assertNotEqual(response(s,100,1000).transmission,response(a,100,1000).transmission)
        self.assertNotEqual(response(s,100,1000).transmission,response(b,100,1000).transmission)

    def test_orientation(self):
        a=response(matched((GRAPHITE_Z,)),100,2*pi*1000)
        b=response(matched((GRAPHITE_Y,)),100,2*pi*1000)
        self.assertNotEqual(a.transmission,b.transmission)

    def test_passivity_reciprocity_scaling(self):
        for m in (BI,GRAPHITE_Z,COMPOSITE,MAG,NIZN,MNZN):
            s=matched((m,)); a=response(s,100,10000); b=response(s[::-1],100,10000)
            self.assertGreaterEqual(a.absorbed,0)
            self.assertAlmostEqual(a.transmission,b.transmission)
            self.assertAlmostEqual(response(s,100,10000,.002).absorbed,4*a.absorbed)

    def test_thermal(self):
        a=response(matched(),100,1000)
        b=response(matched(insulator=ALN),100,1000)
        self.assertLess(b.thermal_resistance,a.thermal_resistance)

    def test_invalid(self):
        with self.assertRaises(ValueError): response([],100,1000)
        with self.assertRaises(ValueError): response(matched(),100,-1)
        with self.assertRaises(ValueError): ablate(matched(),'bad','magnetic')
        with self.assertRaises(ValueError): Material('bad',1,-1,1,1,1)
