"""Linear 1-D longitudinal dielectric piezoelectric stack, SI units.
Laterally clamped strain, uniform axial traction and D, no free interface charge.
V denotes integral E dz (potential drop); not a conducting ZnO transport model.
"""
from dataclasses import dataclass
import numpy as np
import unittest

ZNO_SOURCE='https://doi.org/10.3390/s100201232' # Table 2, illustrative published FEM coefficients
@dataclass(frozen=True)
class Layer:
    thickness: float
    C: float # Pa, constant electric field
    e: float # C/m²
    eps: float # F/m, constant strain

def zno(thickness, polarity=1):
    if polarity not in (-1,1): raise ValueError('polarity must be +/-1')
    return Layer(thickness,2.08e11,polarity*1.22,7.79e-11)

def solve(layers, traction=0., *, voltage=None, D=None):
    if (voltage is None)==(D is None): raise ValueError('exactly one electrical control')
    a=np.asarray([[l.thickness,l.C,l.e,l.eps] for l in layers],float)
    if a.ndim!=2 or a.shape[1]!=4 or not np.isfinite(a).all() or not np.isfinite(traction): raise ValueError('invalid layers/traction')
    t,C,e,eps=a.T
    if np.any(t<=0) or np.any(C<=0) or np.any(eps<=0): raise ValueError('positive thickness, stiffness, permittivity required')
    with np.errstate(over='raise',invalid='raise',divide='raise',under='ignore'):
        eff=eps+e**2/C
        if voltage is not None:
            if not np.isfinite(voltage): raise ValueError('invalid voltage')
            D=(voltage+np.sum(t*e*traction/(C*eff)))/np.sum(t/eff)
        if not np.isfinite(D): raise ValueError('invalid displacement')
        E=(D-e*traction/C)/eff
        s=(traction+e*E)/C
        U=np.sum(t*(C*s*s+eps*E*E))/2
        v=t@E; x=t@s
    if not np.isfinite(np.r_[D,E,s,U,v,x]).all(): raise ValueError('nonfinite result')
    return dict(D=float(D),voltage=float(v),strain=s.tolist(),field=E.tolist(),elongation=float(x),energy_per_area=float(U),work_identity_residual=float(2*U-traction*x-D*v))

class Tests(unittest.TestCase):
    def test_free(self):
        l=zno(.001); r=solve([l],voltage=100.)
        self.assertAlmostEqual(r['elongation'],l.e*100/l.C,places=18)
    def test_charge(self):
        l=zno(.001); r=solve([l],1e6,D=0.)
        self.assertAlmostEqual(r['strain'][0],1e6/(l.C+l.e*l.e/l.eps),places=15)
    def test_series(self):
        l=[Layer(.001,1e9,0,1e-10),Layer(.002,1e9,0,2e-10)]
        r=solve(l,voltage=100); self.assertAlmostEqual(r['field'][0]/r['field'][1],2); self.assertAlmostEqual(r['D'],5e-6)
    def test_split(self):
        r=solve([zno(.002)],2e6,voltage=10); q=solve([zno(.001),zno(.001)],2e6,voltage=10)
        for k in ('D','elongation','energy_per_area'): self.assertAlmostEqual(r[k],q[k],places=15)
    def test_reciprocity(self):
        l=[zno(.001),Layer(.002,1e9,.1,2e-10)]; q=solve(l,voltage=1); r=solve(l,traction=1,voltage=0)
        self.assertAlmostEqual(q['elongation'],r['D'],places=18)
    def test_reversal(self):
        self.assertAlmostEqual(solve([zno(.001)],voltage=1)['elongation'],-solve([zno(.001,-1)],voltage=1)['elongation'],places=18)
    def test_energy(self):
        r=solve([zno(.001),zno(.002,-1)],traction=2e6,voltage=100)
        self.assertLess(abs(r['work_identity_residual']),1e-12); self.assertGreater(r['energy_per_area'],0)
    def test_roundtrip(self):
        l=[zno(.001),zno(.002,-1)]; r=solve(l,traction=2e6,voltage=100); q=solve(l,traction=2e6,D=r['D']); self.assertAlmostEqual(q['voltage'],100)
    def test_invalid(self):
        for l in ([],[Layer(0,1,1,1)],[Layer(1,1,1,-1)],[Layer(1,1,float('nan'),1)]):
            with self.assertRaises(ValueError): solve(l,voltage=1)
        with self.assertRaises(ValueError): solve([zno(1)],D=1,voltage=1)
