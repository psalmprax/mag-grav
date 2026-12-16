"""Weak-field mass-current and Maxwell cross-term null benchmarks (SI except symbolic c=1).
Not a plasma model, vehicle design, or complete gravitating apparatus.
"""
import math
import unittest
import numpy as np
import sympy as sp
from scipy.integrate import quad_vec
G=6.67430e-11
C=299792458.0


def _check(m,r,v):
    if not all(math.isfinite(x) for x in (m,r,v)) or m<=0 or r<=0 or abs(v)>0.01*C:
        raise ValueError('positive mass/radius and slow-motion domain required')
    if G*m/(r*C*C)>1e-4:
        raise ValueError('weak-field domain required')


def axis_drag(m,r,v,z):
    """Leading-order gyroscope precession from stationary circular mass current."""
    _check(m,r,v)
    if not math.isfinite(z): raise ValueError('nonfinite location')
    return 2*G*m*r*v/(C*C*math.hypot(r,z)**3)


def drag_integral(m,r,v,point):
    """Independent vector mass-current integral, excluding thin-ring singularity."""
    _check(m,r,v)
    p=np.asarray(point,dtype=float)
    if p.shape!=(3,) or not np.isfinite(p).all(): raise ValueError('invalid point')
    if math.hypot(math.hypot(p[0],p[1])-r,p[2])<0.05*r:
        raise ValueError('near-filament regime unsupported')
    def f(t):
        d=(p/r)-np.array([math.cos(t),math.sin(t),0.])
        tangent=np.array([-math.sin(t),math.cos(t),0.])
        return np.cross(tangent,d)/np.linalg.norm(d)**3
    integral,error=quad_vec(f,0,2*math.pi,epsabs=1e-12,epsrel=1e-12)
    return G*m*v/(math.pi*C*C*r*r)*integral


def kinetic(m,v):
    if not math.isfinite(m) or m<=0 or not math.isfinite(v) or abs(v)>=C:
        raise ValueError('invalid mass/velocity')
    b2=(v/C)**2
    s=math.sqrt(1-b2)
    return m*C*C*b2/(s*(1+s))


def energy_ledger(m,v,reservoir):
    """Symmetric internal excitation, with ideal energy reservoir, no net momentum.
    Rest mass m is combined moving matter; support changes excluded by assumption.
    This ledger is not a mechanically self-consistent spinning body.
    """
    k=kinetic(m,v)
    if not math.isfinite(reservoir) or reservoir<k: raise ValueError('insufficient internal energy')
    return {'kinetic_J':k,'reservoir_change_J':-k,'total_change_J':math.fsum([k,-k]),
            'moving_subsystem_mass_energy_change_kg':k/C**2,'closed_mass_change_kg':0.0}


def maxwell_cross():
    """Source-free uniform static E_x plus E_z/B_y travelling wave. c=eps0=1.
    Local ideal fields, infinite plane wave, not a finite apparatus.
    """
    x,t=sp.symbols('x t',real=True)
    e0,e=sp.symbols('E0 E',real=True)
    w=e*sp.cos(x-t)
    E=sp.Matrix([e0,0,w]); B=sp.Matrix([0,-w,0])
    u=(E.dot(E)+B.dot(B))/2
    S=E.cross(B)
    flux=sp.eye(3)*u-E*E.T-B*B.T
    residual=[sp.simplify(sp.diff(u,t)+sp.diff(S[0],x))]
    residual += [sp.simplify(sp.diff(S[i],t)+sp.diff(flux[i,0],x)) for i in range(3)]
    mean_cross=sp.simplify(sp.integrate(S[2],(t,x,x+2*sp.pi))/(2*sp.pi))
    return {'energy_density':u,'momentum_density':S,'momentum_flux':flux,'residuals':residual,'average_transverse_flux':mean_cross}


def benchmark():
    m,r,v=100.,1.,100. # abstract slow mass current; not device parameters
    a=axis_drag(m,r,v,0.)
    pts=[0.,.5,1.,2.,10.]
    k=kinetic(m,v)
    return {'scope':'abstract weak-field ring; no plasma or confinement design',
        'reference':{'mass_kg':m,'radius_m':r,'speed_m_s':v},
        'axis': [{'z_m':z,'precession_rad_s':axis_drag(m,r,v,z), 'quadrature_rad_s':float(drag_integral(m,r,v,[0,0,z])[2])} for z in pts],
        'central_precession_rad_s':a,'earth_rotation_rad_s_reference':7.292115e-5,
        'relative_to_earth_rotation':a/7.292115e-5,
        'kinetic_energy_ledger':energy_ledger(m,v,2*k),
        'closed_mass_target_kg_for_1000kg_89pct':890.,'equivalent_energy_J':890*C*C,
        'maxwell_residuals':[str(s) for s in maxwell_cross()['residuals']],
        'mean_transverse_cross_flux':str(maxwell_cross()['average_transverse_flux'])}

class TestRotation(unittest.TestCase):
    def test_axis_integral(self):
        for z in [0,.5,1,3,10]:
            exact=axis_drag(100,1,100,z); numerical=drag_integral(100,1,100,[0,0,z])
            np.testing.assert_allclose(numerical,[0,0,exact],rtol=1e-11,atol=abs(exact)*1e-12)
    def test_rotation_reverse(self):
        p=[.3,.5,1.2]
        np.testing.assert_allclose(drag_integral(10,2,100,p),-drag_integral(10,2,-100,p),rtol=1e-12,atol=0)
    def test_zero(self): self.assertEqual(axis_drag(100,1,0,0),0)
    def test_even_axis(self): self.assertEqual(axis_drag(100,1,100,2),axis_drag(100,1,100,-2))
    def test_far_axis(self):
        z=1000.; a=axis_drag(100,1,100,z); dipole=2*G*100*100/(C*C*z**3)
        self.assertAlmostEqual(a/dipole,1,places=5)
    def test_far_equator(self):
        z=1000.; a=drag_integral(100,1,100,[z,0,0])[2]; dipole=-G*100*100/(C*C*z**3)
        self.assertAlmostEqual(a/dipole,1,places=5)
    def test_rotational_symmetry(self):
        a=drag_integral(100,1,100,[.5,0,2]); b=drag_integral(100,1,100,[0,.5,2]);
        np.testing.assert_allclose(b,[-a[1],a[0],a[2]],rtol=1e-12,atol=1e-35)
    def test_scaling(self): self.assertEqual(axis_drag(200,1,100,0),2*axis_drag(100,1,100,0))
    def test_invalid(self):
        for args in [(0,1,1,0),(1,0,1,0),(1,1,C,0),(1,1,1,float('nan')),(1e30,1,1,0)]:
            with self.assertRaises(ValueError): axis_drag(*args)
    def test_singular(self):
        with self.assertRaises(ValueError): drag_integral(100,1,100,[1,0,0])
    def test_energy_slow(self): self.assertAlmostEqual(kinetic(100,100)/500000,1,places=10)
    def test_energy_relativistic(self): self.assertAlmostEqual(kinetic(1,.6*C)/C**2,.25,places=14)
    def test_energy_zero(self): self.assertEqual(kinetic(1,0),0)
    def test_energy_invalid(self):
        with self.assertRaises(ValueError): kinetic(1,C)
    def test_closed_ledger(self):
        d=energy_ledger(100,100,1e6); self.assertEqual(d['total_change_J'],0); self.assertGreater(d['moving_subsystem_mass_energy_change_kg'],0); self.assertEqual(d['closed_mass_change_kg'],0)
    def test_no_free_energy(self):
        with self.assertRaises(ValueError): energy_ledger(100,100,1)
    def test_maxwell_local(self): self.assertEqual(maxwell_cross()['residuals'],[0]*4)
    def test_maxwell_average(self): self.assertEqual(maxwell_cross()['average_transverse_flux'],0)
    def test_maxwell_cross_nonzero(self): self.assertNotEqual(maxwell_cross()['momentum_density'][2],0)
    def test_mass_target(self): self.assertEqual(benchmark()['equivalent_energy_J'],890*C*C)
