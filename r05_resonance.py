"""Linear force-to-displacement calibration for externally supported oscillator.
No free-flight or anomalous mass inference. Sinusoidal force amplitude in N.
"""
import math
import unittest
from r04_dynamics import simulate,Drive

def amplitude(mass,f0,Q,frequency,force):
    if not all(map(math.isfinite,(mass,f0,Q,frequency,force))) or min(mass,f0,Q)<=0 or min(frequency,force)<0: raise ValueError('invalid oscillator')
    w0=2*math.pi*f0; r=frequency/f0
    return force/(mass*w0*w0*math.hypot(1-r*r,r/Q))

def square_fundamental(delta_force,duty):
    if not all(map(math.isfinite,(delta_force,duty))) or delta_force<0 or not 0<=duty<=1: raise ValueError('invalid pulse')
    if duty in (0,1): return 0.
    return 2*delta_force*math.sin(math.pi*duty)/math.pi

class Tests(unittest.TestCase):
    def test_static(self): self.assertAlmostEqual(amplitude(1,1,100,0,1),1/(2*math.pi)**2)
    def test_resonance(self): self.assertAlmostEqual(amplitude(1,1,100,1,1),100/(2*math.pi)**2)
    def test_square(self): self.assertAlmostEqual(square_fundamental(1,.5),2/math.pi); self.assertEqual(square_fundamental(1,1),0)
    def test_reported_scale(self): self.assertTrue(1e-7<amplitude(.000128,17.6,55,17.6,5e-9)<2e-7)
    def test_invalid(self):
        with self.assertRaises(ValueError): amplitude(0,1,1,1,1)
    def test_energy_cancellation(self):
        a=simulate(1,1,Drive(0,2,2),.4,8); b=simulate(1,1,Drive(0,2,2),.4,8,height=1e15,beta=0)
        self.assertEqual(a,b)
