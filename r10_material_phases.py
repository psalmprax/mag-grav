"""Reduced, provenance-linked bulk Al and homogeneous BiFeO3 phase models.
Neither is a microscopic, interface, dynamical or gravitational model.
"""
import numpy as np
from scipy.constants import mu_0, Boltzmann, electron_volt
from scipy.optimize import brentq
import unittest

AL_TC=1.2 # K, OpenStax University Physics 2, section 9.6
AL_BC0=.010 # T, same source, rounded

def aluminium(T,B=0):
    """Parabolic critical-field approximation, ideal bulk type-I, no demagnetization.
    Condensation quantity is FREE energy density, not internal energy/mass.
    B is applied vacuum-equivalent field magnitude in tesla.
    """
    if not np.isfinite([T,B]).all() or T<0 or B<0: raise ValueError('invalid T or B')
    bc=AL_BC0*max(0.,1-(min(T,AL_TC)/AL_TC)**2)
    condensation=bc**2/(2*mu_0)
    # Compare Gibbs free energies at fixed applied field (ideal geometry).
    delta=(B*B-bc*bc)/(2*mu_0)
    state='normal' if T>=AL_TC or B>bc else 'coexistence' if B==bc else 'superconducting'
    return dict(critical_field_T=bc,condensation_free_energy_J_m3=condensation,
                superconducting_minus_normal_G_J_m3=delta if T<AL_TC else None,state=state,
                weak_coupling_zero_T_gap_meV=1.764*Boltzmann*AL_TC/electron_volt*1000)

# Coefficients from https://doi.org/10.1002/adma.202306029, phase-field model methods.
# Homogeneous [001] or [111] ray, no gradients, strain relaxation, magnetism or domains.
def bfo_coefficients(T,axis='001'):
    if not np.isfinite(T) or T<0 or axis not in ('001','111'): raise ValueError('invalid T or axis')
    a=4.6e5*(T-1103); b11=2.3e8; b12=3.1e8; c111=6e7; c112=-3.3e5; c123=-1.78e8
    if axis=='001': return a,b11,c111
    return a,(b11+b12)/3,(3*c111+6*c112+c123)/27

def bfo_energy(p,T,E=0,axis='001'):
    a,b,d=bfo_coefficients(T,axis)
    if not np.isfinite([p,E]).all(): raise ValueError('nonfinite field or polarization')
    return ((d*p*p+b)*p*p+a)*p*p-E*p

def bfo_equilibrium(T,E=0,axis='001'):
    """Global minimum on a single polarization ray for b,d>0.
    Sign symmetry and monotonic derivative above the unbiased minimum
    establish the global branch. Other stationary roots are diagnostic only.
    """
    a,b,d=bfo_coefficients(T,axis)
    if not np.isfinite(E) or b<=0 or d<=0: raise ValueError('invalid polynomial')
    p0=np.sqrt(-4*a/(4*b+np.sqrt(16*b*b-48*d*a))) if a<0 else 0.
    def record(p):
        p=float(p)
        return dict(polarization_C_m2=p,energy_J_m3=bfo_energy(p,T,E,axis),curvature=2*a+12*b*p*p+30*d*p**4,
                    stationarity_residual=2*a*p+4*b*p**3+6*d*p**5-E)
    if E==0:
        best=[record(-p0),record(p0)] if p0>0 else [record(0)]
    else:
        def slope(p): return 2*a*p+4*b*p**3+6*d*p**5-abs(E)
        hi=max(1.,2*p0)
        while slope(hi)<0: hi*=2
        # roundoff in p0 must not prevent bracketing for tiny fields
        lo=p0 if slope(p0)<=0 else max(0.,np.nextafter(p0,0.))
        if slope(lo)>0: lo=0.
        best=[record(np.copysign(brentq(slope,lo,hi,xtol=1e-14),E))]
    roots=np.roots([6*d,0,4*b,0,2*a,-E])
    candidates=[record(r.real) for r in roots if abs(r.imag)<=1e-8*max(1.,abs(r.real))]
    return dict(global_minima=best,stationary=candidates,axis=axis)

class Tests(unittest.TestCase):
    def test_al_zero(self): self.assertAlmostEqual(aluminium(0)['critical_field_T'],AL_BC0)
    def test_al_normal(self): self.assertEqual(aluminium(300)['state'],'normal')
    def test_al_boundary(self): self.assertEqual(aluminium(.6,.0075)['state'],'coexistence')
    def test_al_quench(self): self.assertEqual(aluminium(.6,.008)['state'],'normal')
    def test_al_energy(self): self.assertAlmostEqual(aluminium(0)['condensation_free_energy_J_m3'],AL_BC0**2/(2*mu_0))
    def test_al_invalid(self):
        for t,b in [(-1,0),(0,-1),(np.nan,0)]:
            with self.assertRaises(ValueError): aluminium(t,b)
    def test_bfo_symmetry(self):
        for axis in ['001','111']:
            p=bfo_equilibrium(300,axis=axis)['global_minima']; self.assertEqual(len(p),2); self.assertAlmostEqual(p[0]['polarization_C_m2'],-p[1]['polarization_C_m2'])
    def test_bfo_hot(self): self.assertAlmostEqual(bfo_equilibrium(1200)['global_minima'][0]['polarization_C_m2'],0)
    def test_bfo_bias(self): self.assertGreater(bfo_equilibrium(300,1e7)['global_minima'][0]['polarization_C_m2'],0)
    def test_bfo_field_reverse(self): self.assertAlmostEqual(bfo_equilibrium(300,1e7)['global_minima'][0]['polarization_C_m2'],-bfo_equilibrium(300,-1e7)['global_minima'][0]['polarization_C_m2'])
    def test_bfo_residual(self):
        for axis in ['001','111']:
            for T in [100,300,1103,1200]:
                for E in [-1e7,0,1e7]:
                    for p in bfo_equilibrium(T,E,axis)['global_minima']:
                        self.assertLess(abs(p['stationarity_residual']),1e-4); self.assertGreaterEqual(p['curvature'],-1e-5)
    def test_bfo_independent_ray(self):
        p=.7; a,b,d=bfo_coefficients(300,'111'); x=np.full(3,p/np.sqrt(3)); x2=x*x
        f=a*sum(x2)+2.3e8*sum(x2**2)+3.1e8*sum(x2[i]*x2[j] for i in range(3) for j in range(i+1,3))+6e7*sum(x2**3)-3.3e5*sum(x2[i]**2*x2[j] for i in range(3) for j in range(3) if i!=j)-1.78e8*np.prod(x2)
        self.assertAlmostEqual(bfo_energy(p,300,axis='111')/f,1)
    def test_bfo_invalid(self):
        with self.assertRaises(ValueError): bfo_coefficients(300,'bad')

    def test_tiny_bias(self):
        self.assertEqual(len(bfo_equilibrium(300,1e-6)['global_minima']),1)
        self.assertGreater(bfo_equilibrium(300,1e-6)['global_minima'][0]['polarization_C_m2'],0)
    def test_critical(self):
        self.assertEqual(len(bfo_equilibrium(1103)['global_minima']),1)
        self.assertEqual(bfo_equilibrium(1103)['global_minima'][0]['polarization_C_m2'],0)
