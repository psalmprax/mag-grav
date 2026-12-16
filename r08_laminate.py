"""Reduced, dimensionless common-strain laminate model, fixed E/H controls.
Free energy per layer: c*s^2/2 + b*s^4/4 - (e*E+q*H)*s - a*E*H.
No material-specific calibration, no electrostatic interface boundary solver.
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
import unittest

@dataclass(frozen=True)
class Layer:
    fraction: float
    stiffness: float
    quartic: float = 0.
    piezo: float = 0.
    magnetostrictive: float = 0.
    direct: float = 0.

def response(layers,E,H):
    if not layers: raise ValueError('empty laminate')
    arr=np.array([[l.fraction,l.stiffness,l.quartic,l.piezo,l.magnetostrictive,l.direct] for l in layers],float)
    if not np.isfinite(arr).all() or not np.isfinite([E,H]).all(): raise ValueError('nonfinite parameter')
    f,c,b,e,q,a=arr.T
    if np.any(f<=0) or not np.isclose(f.sum(),1,rtol=0,atol=1e-12) or np.any(c<=0) or np.any(b<0): raise ValueError('invalid fractions or nonconvex model')
    C,B,P,M,A=f@c,f@b,f@e,f@q,f@a
    drive=P*E+M*H
    if not np.isfinite(drive): raise ValueError('drive overflow')
    s=drive/C if B==0 or drive==0 else brentq(lambda z:C*z+B*z**3-drive,min(0,drive/C),max(0,drive/C),xtol=1e-14)
    k=C+3*B*s*s
    return {'strain':float(s),'energy':float(C*s*s/2+B*s**4/4-drive*s-A*E*H),'polarization':float(P*s+A*H),'magnetic_response':float(M*s+A*E),'cross_response':float(A+P*M/k),'force_residual':float(C*s+B*s**3-drive)}

class Tests(unittest.TestCase):
    def setUp(self): self.layers=[Layer(.5,2,1,piezo=1),Layer(.5,4,2,magnetostrictive=2)]
    def test_emergent(self): self.assertAlmostEqual(response(self.layers,0,0)['cross_response'],1/6)
    def test_no_coupling(self): self.assertEqual(response([Layer(1,2,piezo=1)],1,1)['cross_response'],0)
    def test_reciprocity(self):
        E,H=.4,.8; d=1e-5; r=response(self.layers,E,H)['cross_response']; self.assertAlmostEqual(r,(response(self.layers,E,H+d)['polarization']-response(self.layers,E,H-d)['polarization'])/(2*d),places=9); self.assertAlmostEqual(r,(response(self.layers,E+d,H)['magnetic_response']-response(self.layers,E-d,H)['magnetic_response'])/(2*d),places=9)
    def test_energy_derivative(self):
        d=1e-5; self.assertAlmostEqual(response(self.layers,.4,.8)['polarization'],-(response(self.layers,.4+d,.8)['energy']-response(self.layers,.4-d,.8)['energy'])/(2*d),places=9)
    def test_equilibrium(self): self.assertLess(abs(response(self.layers,.4,.8)['force_residual']),1e-12)
    def test_order_invariant(self): self.assertEqual(response(self.layers,1,1),response(self.layers[::-1],1,1))
    def test_invalid(self):
        for layers in ([],[Layer(.9,1)],[Layer(1,-1)],[Layer(1,1,-1)],[Layer(1,1,piezo=float('nan'))]):
            with self.assertRaises(ValueError): response(layers,1,1)
    def test_zero_drive(self): self.assertEqual(response(self.layers,0,0)['strain'],0)
