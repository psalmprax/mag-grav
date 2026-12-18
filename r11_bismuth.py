"""Reduced, zero-field anisotropic Dirac model for a single Bi L valley.
Gap 15.3 meV: doi:10.1038/s41598-018-38206-x. Velocities supplied by caller;
example velocities are illustrative, not a calibrated Bi parameter set.
Wave vector in m^-1, energies in meV, velocities in m/s.
"""
import unittest
import numpy as np
from scipy.constants import hbar, elementary_charge, electron_mass
HBAR_MEV_S = hbar / elementary_charge * 1000
PAULI = (np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1.,-1.]))
BETA=np.kron(PAULI[2],np.eye(2))
ALPHA=tuple(np.kron(PAULI[0],p) for p in PAULI)

def parameters(gap_mev,velocity):
    v=np.asarray(velocity,dtype=float)
    if v.shape!=(3,) or not np.all(np.isfinite(v)) or np.any(v<=0) or not np.isfinite(gap_mev) or gap_mev<=0:
        raise ValueError('positive finite gap and three principal velocities required')
    return gap_mev/2,v

def bands(k, velocity, gap_mev=15.3):
    d,v=parameters(gap_mev,velocity); k=np.asarray(k,dtype=float)
    if k.shape!=(3,) or not np.all(np.isfinite(k)): raise ValueError('finite three-vector required')
    p=HBAR_MEV_S*v*k
    H=d*BETA+sum(a*q for a,q in zip(ALPHA,p))
    E=np.hypot(d,np.linalg.norm(p))
    if not np.isfinite(E) or not np.all(np.isfinite(H)): raise ValueError('overflow')
    return dict(hamiltonian=H,energy_mev=E,spectrum_mev=np.linalg.eigvalsh(H),group_velocity=v*p/E)

def effective_mass(velocity,gap_mev=15.3):
    d,v=parameters(gap_mev,velocity)
    return d*elementary_charge/1000/v**2

class Tests(unittest.TestCase):
    v=[1e5,2e5,5e5]
    def test_clifford(self):
        for i,a in enumerate((BETA,*ALPHA)):
            for j,b in enumerate((BETA,*ALPHA)):
                np.testing.assert_allclose(a@b+b@a,2*np.eye(4) if i==j else np.zeros((4,4)))
    def test_gap(self): np.testing.assert_allclose(bands([0]*3,self.v)['spectrum_mev'],[-7.65,-7.65,7.65,7.65])
    def test_spectrum(self):
        for k in ([1e7,2e7,-3e7],[-2e8,0,1e8],[0,0,0]):
            b=bands(k,self.v); e=b['energy_mev']; np.testing.assert_allclose(b['spectrum_mev'],[-e,-e,e,e]); np.testing.assert_allclose(b['hamiltonian'],b['hamiltonian'].conj().T)
    def test_group_velocity(self):
        k=np.array([1e7,2e7,3e7]); dk=100.; v=bands(k,self.v)['group_velocity']
        for i in range(3):
            dx=np.eye(3)[i]*dk
            derivative=(bands(k+dx,self.v)['energy_mev']-bands(k-dx,self.v)['energy_mev'])/(2*dk*HBAR_MEV_S)
            self.assertAlmostEqual(derivative/v[i],1,places=7)
    def test_mass_curvature(self):
        m=effective_mass(self.v); k=1e5
        for i in range(3):
            e=bands(np.eye(3)[i]*k,self.v)['energy_mev']; pred=hbar*hbar*k*k/(2*m[i])/elementary_charge*1000
            self.assertAlmostEqual((e-7.65)/pred,1,places=4)
    def test_negative_band(self): self.assertTrue(np.all(effective_mass(self.v)>0))
    def test_invalid(self):
        for v in ([0,1,1],[1,2],[-1,1,1],[1,float('nan'),1]):
            with self.assertRaises(ValueError): bands([0]*3,v)
        with self.assertRaises(ValueError): bands([0]*3,self.v,0)
        with self.assertRaises(ValueError): bands([0,0,float('inf')],self.v)
