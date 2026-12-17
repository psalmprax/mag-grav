import unittest
from math import pi, exp
import numpy as np
from edfi.external_force import solve, benchmark
from edfi.material_screen import MU0, matched, BI, Material


class TestExternalForce(unittest.TestCase):
    def test_vacuum(self):
        r=solve(matched(),100,1000,.01,0,.01)
        self.assertEqual(r.pressure,0)
        self.assertEqual(r.ground_power,0)
        self.assertGreater(r.stack_power,0)

    def test_bare_sheet_analytic(self):
        k,w,g,s,K=100,2*pi*1000,.01,1e5,2
        q=np.sqrt(k*k+1j*w*MU0*s)
        a=MU0*K*exp(-k*g)/(k+q)
        r=solve([],k,w,g,s,.01,K)
        self.assertAlmostEqual(r.pressure,abs(a)**2*(abs(q)**2-k*k)/(4*MU0),places=17)
        self.assertAlmostEqual(r.ground_power,w*abs(a)**2*q.imag/(2*MU0),places=15)

    def test_power_and_scale(self):
        a=solve(matched((BI,)),100,1000,.01,1,.01)
        b=solve(matched((BI,)),100,1000,.01,1,.01,3)
        self.assertAlmostEqual(a.input_power,a.stack_power+a.ground_power+a.sheet_power)
        self.assertAlmostEqual(b.pressure/a.pressure,9)
        self.assertAlmostEqual(b.force_per_watt/a.force_per_watt,1)

    def test_gap(self):
        a=solve([],100,1000,.01,1,.01)
        b=solve([],100,1000,.02,1,.01)
        self.assertAlmostEqual(b.pressure/a.pressure,exp(-2))

    def test_ideal_limit(self):
        k,w,g=100,1000,.01
        a=solve([],k,w,g,1e15,.01)
        expected=MU0*exp(-2*k*g)/4
        self.assertAlmostEqual(a.pressure/expected,1,places=3)

    def test_vacuum_layer(self):
        v=Material('vac',1,0,1,1,1)
        a=solve([(v,.002)],100,1000,.01,1,.01)
        b=solve([],100,1000,.012,1,.01)
        self.assertAlmostEqual(a.pressure/b.pressure,1)

    def test_matched_benchmark(self):
        for a in benchmark().values():
            self.assertAlmostEqual(a.mass,7.765)
            self.assertGreater(a.force_per_watt,0)
            self.assertGreater(a.input_power,a.sheet_power)

    def test_invalid(self):
        for k,w,g,s,r in [(0,1000,.01,1,.01),(100,-1,.01,1,.01),(100,1000,0,1,.01),(100,1000,.01,-1,.01),(100,1000,.01,1,0)]:
            with self.assertRaises(ValueError): solve([],k,w,g,s,r)
