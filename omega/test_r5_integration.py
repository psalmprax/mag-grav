"""Full-checkout integration of R3 and R4 with the R5 energy wrapper."""
import unittest
from math import sin
from omega.coupled import Model, State
from omega.r4 import Reservoir
from omega.r5 import onboard_step


class TestR5Integration(unittest.TestCase):
    def test_coupled_reservoir(self):
        m=Model(); s=State(.05,0,0,0); b=Reservoir(.01,.01)
        initial=m.energy(s)+b.remaining
        ambient=conversion=0.
        for n in range(100):
            s,b,l=onboard_step(m,s,b,1e-4,sin(500*(n+.5)*1e-4))
            ambient+=l['ambient_J']; conversion+=l['conversion_heat_J']
            self.assertLess(abs(l['onboard_residual_J']),1e-10)
        thermal=sum(c*(t-300) for c,t in zip(m.capacity,s.temperature))
        self.assertAlmostEqual(initial,m.energy(s)+b.remaining+thermal+ambient+conversion,places=10)
        self.assertLess(b.remaining,.01)
        with self.assertRaises(ValueError):
            onboard_step(m,State(.05,0,0,0),Reservoir(.01,0),1e-3,1)
