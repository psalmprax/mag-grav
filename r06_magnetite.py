"""Minimal inverse-spinel formula-unit spin cluster, not a bulk microscopic model.
A Fe3+ S=5/2, B Fe3+ S=5/2, B Fe2+ S=2; equal A-B bonds and B-B coupling.
J>0 antiferromagnetic in this implementation. Defaults illustrative meV, not a fit.
"""
import numpy as np
from scipy.constants import electron_volt, physical_constants, k
from r05_manybody import model,equilibrium
import unittest
MEV=1e-3*electron_volt; MUB=physical_constants['Bohr magneton'][0]
SPINS=(2.5,2.5,2.)

def cluster(jab=2.38,jbb=-.3,B=0.):
    return model(SPINS,[(0,1,jab*MEV),(0,2,jab*MEV),(1,2,jbb*MEV)],[2*MUB]*3,B)

def spectrum(jab=2.38,jbb=-.3,B=0.):
    """Analytic complete spectrum, in meV, via coupled angular momenta. Equal AB, g=2."""
    if not np.isfinite([jab,jbb,B]).all(): raise ValueError('nonfinite inputs')
    a,b,c=SPINS; out=[]
    for sb2 in range(1,10,2):
        sb=sb2/2
        for st2 in range(round(2*abs(a-sb)),round(2*(a+sb))+1,2):
            st=st2/2
            E=.5*jab*(st*(st+1)-a*(a+1)-sb*(sb+1))+.5*jbb*(sb*(sb+1)-b*(b+1)-c*(c+1))
            for m2 in range(-st2,st2+1,2): out.append(E-B*2*MUB*(m2/2)/MEV)
    return np.sort(out)

class Tests(unittest.TestCase):
    def test_dimension(self): self.assertEqual(len(spectrum()),180)
    def test_complete_spectrum(self):
        for ab,bb,B in [(2.38,-.3,0),(2.38,-.3,3),(-1,.5,1),(0,0,0)]:
            H,M=cluster(ab,bb,B); np.testing.assert_allclose(np.linalg.eigvalsh(H.toarray()/MEV),spectrum(ab,bb,B),atol=1e-12)
    def test_ferrimagnetic_multiplet(self):
        s=spectrum(); self.assertEqual(np.count_nonzero(np.isclose(s,s[0],atol=1e-10)),5)
    def test_ground_moment(self):
        d=1e-3; m=-(spectrum(B=d)[0]-spectrum(B=0)[0])*MEV/d; np.testing.assert_allclose(m/MUB,4,rtol=1e-9)
    def test_thermal_reference(self):
        H,M=cluster(B=1); r=equilibrium(H,M,120); e=spectrum(B=1)*MEV; p=np.exp(-(e-e[0])/(k*120)); p/=p.sum(); np.testing.assert_allclose(r['internal_energy_J'],p@e,atol=1e-33)
    def test_invalid(self):
        with self.assertRaises(ValueError): spectrum(np.nan)
