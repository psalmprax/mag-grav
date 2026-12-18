"""Scoped SI spin and Casimir benchmarks, and SSH band curvature. No new force claim."""
import math
import unittest
import numpy as np
from scipy.constants import hbar, c, m_e, physical_constants, electron_volt, g
from scipy.integrate import quad

MU_B = physical_constants['Bohr magneton'][0]
AMU = physical_constants['atomic mass constant'][0]
HISTORICAL_G = 6.24e-15  # 2018 NV, electron-nucleon scalar-pseudoscalar, lambda=20 um only
HISTORICAL_RANGE = 20e-6


def positive(*values):
    if not all(math.isfinite(x) and x > 0 for x in values):
        raise ValueError('finite positive parameters required')


def finite(*values):
    if not all(math.isfinite(x) for x in values):
        raise ValueError('finite parameters required')


def spin_proxy(magnetization=480e3, spin_fraction=1.):
    """Net Pauli polarization density IF spin-only g=2 (not total spin count)."""
    finite(magnetization, spin_fraction)
    if magnetization < 0 or not 0 <= spin_fraction <= 1:
        raise ValueError('invalid magnetization or spin fraction')
    return magnetization * spin_fraction / MU_B


def historical_limit(operator, force_range):
    positive(force_range)
    if operator == 'electron_nucleon_scalar_pseudoscalar' and math.isclose(force_range, HISTORICAL_RANGE, rel_tol=1e-12, abs_tol=0):
        return HISTORICAL_G
    return None  # not applicable, NOT unconstrained or compatible


def slab_acceleration(d, source_thickness, target_thickness, force_range, ns, coupling):
    """Infinite lateral planes, uniform normal spin, point/volume mean acceleration.
    Sign convention positive coupling => repulsion for chosen polarization.
    Nucleon count per kg approximated by 1/AMU. Static pairwise additive.
    """
    positive(d, source_thickness, target_thickness, force_range)
    finite(ns, coupling)
    if ns < 0: raise ValueError('spin density must be nonnegative')
    x = target_thickness / force_range
    avg = -math.expm1(-x)/x
    return coupling * hbar**2 * ns/(4*m_e*AMU) * math.exp(-d/force_range) * (-math.expm1(-source_thickness/force_range)) * avg


def disk_kernel(s, radius, force_range):
    r = math.hypot(s, radius)
    delta = radius*(radius/(r+s))
    return math.exp(-s/force_range)*(-math.expm1(-math.log1p(delta/s)-delta/force_range))


def cylinder_point_acceleration(d, radius, thickness, force_range, ns, coupling):
    """On-axis point nucleon at distance d from finite cylindrical spin source."""
    positive(d, radius, thickness, force_range)
    finite(ns, coupling)
    if ns < 0: raise ValueError('negative spin density')
    pref = coupling*hbar**2*ns/(4*m_e*AMU)
    return pref*(disk_kernel(d,radius,force_range)-disk_kernel(d+thickness,radius,force_range))


def cylinder_point_independent(d, radius, thickness, force_range, ns, coupling):
    """Independent radial integration of -d/ds of pair potential then z integral.
    Lengths scaled by lambda; for validation moderate geometry only.
    """
    positive(d,radius,thickness,force_range)
    finite(ns,coupling)
    if ns<0: raise ValueError('negative spin density')
    D,R,T=d/force_range,radius/force_range,thickness/force_range
    if not (0.01 <= min(D,R,T) and max(D,R,T)<=30):
        raise ValueError('independent quadrature domain exceeded')
    def at_z(s):
        def integrand(rho):
            r=math.hypot(s,rho)
            # pair potential in dimensionless form s exp(-r)(r^-2+r^-3)
            return rho*math.exp(-r)*((s*s/r)*(r**-2+3*r**-3+3*r**-4)-(r**-2+r**-3))
        return quad(integrand,0,R,epsabs=1e-11,epsrel=1e-10)[0]
    return coupling*hbar**2*ns/(4*m_e*AMU)*quad(at_z,D,D+T,epsabs=1e-11,epsrel=1e-10)[0]


def casimir(area, gap):
    """Ideal zero-temperature perfectly conducting parallel plates, interaction only."""
    positive(area,gap)
    k=math.pi**2*hbar*c*area/720
    U=-k/gap**3
    return {'energy_J':U,'force_N':-3*k/gap**4,'mass_equivalent_kg':U/c**2}


def casimir_cycle(area, gap_open, gap_closed, support_energy_change=0.):
    """Quasistatic ideal reversible actuator and battery ledger, no losses.
    Support energy change supplied by caller, NOT a material calculation.
    The accumulator changes by minus total change in potential energies.
    """
    positive(area,gap_open,gap_closed)
    finite(support_energy_change)
    if gap_closed>=gap_open: raise ValueError('closing gap must be smaller')
    u0,u1=casimir(area,gap_open)['energy_J'],casimir(area,gap_closed)['energy_J']
    delta=u1-u0
    battery=-math.fsum([delta,support_energy_change])
    return {'casimir_change_J':delta,'support_change_J':support_energy_change,
            'battery_change_J':battery,'closed_total_change_J':math.fsum([delta,support_energy_change,battery]),
            'return_battery_change_J':-battery,'cycle_battery_change_J':0.,
            'external_export_mass_change_kg':-battery/c**2}


def ssh_band(t1_eV,t2_eV,a_m,k,branch=1):
    """SSH band energy, velocity, inverse curvature mass, fixed unit-cell convention."""
    positive(t1_eV,t2_eV,a_m)
    finite(k)
    if branch not in (-1,1): raise ValueError('branch must be +/-1')
    theta=k*a_m
    # stable near the gap
    e=math.hypot(t1_eV-t2_eV,2*math.sqrt(t1_eV*t2_eV)*math.cos(theta/2))
    if e <= 1e-12*max(t1_eV,t2_eV): raise ValueError('gap closing or unresolved curvature')
    b=t1_eV*t2_eV
    d=-b*math.sin(theta)/e
    dd=-b*math.cos(theta)/e-b*b*math.sin(theta)**2/e**3
    return {'energy_eV':branch*e,'velocity_m_s':branch*electron_volt*a_m*d/hbar,
            'inverse_mass_kg_inv':branch*electron_volt*a_m**2*dd/hbar**2}


def ssh_winding(t1,t2,n=4096):
    positive(t1,t2)
    if not isinstance(n,int) or not 16<=n<=1000000: raise ValueError('invalid grid')
    # Reject if a near-gap path cannot be safely resolved by sampled phase increments.
    if abs(t1-t2)<=4*math.pi*t2/n: raise ValueError('gap closed or grid insufficient')
    theta=np.arange(n)*2*np.pi/n
    z=t1+t2*np.exp(1j*theta)
    increments=np.angle(np.roll(z,-1)/z)
    if np.max(np.abs(increments))>=math.pi/2: raise ValueError('unresolved winding')
    w=float(np.sum(increments)/(2*np.pi))
    if abs(w-round(w))>1e-9: raise ArithmeticError('winding residual')
    return int(round(w))


def com_mass_change(energy_change_J):
    """Rest-frame energy accounting, complete apparatus only; not a band mass."""
    finite(energy_change_J)
    return energy_change_J/c**2


class BreadthTests(unittest.TestCase):
    def test_proxy(self): self.assertAlmostEqual(spin_proxy()*MU_B,480e3)
    def test_proxy_zero(self): self.assertEqual(spin_proxy(spin_fraction=0),0)
    def test_proxy_invalid(self):
        with self.assertRaises(ValueError): spin_proxy(spin_fraction=2)
    def test_bound_applies(self): self.assertEqual(historical_limit('electron_nucleon_scalar_pseudoscalar',20e-6),6.24e-15)
    def test_bound_wrong_operator(self): self.assertIsNone(historical_limit('spin_velocity',20e-6))
    def test_bound_wrong_range(self): self.assertIsNone(historical_limit('electron_nucleon_scalar_pseudoscalar',21e-6))
    def test_spin_reversal(self):
        args=(20e-6,1e-3,1e-2,20e-6,spin_proxy())
        self.assertEqual(slab_acceleration(*args,HISTORICAL_G),-slab_acceleration(*args,-HISTORICAL_G))
    def test_slab_gap(self):
        f=lambda d: slab_acceleration(d,1e-3,1e-2,20e-6,spin_proxy(),HISTORICAL_G)
        self.assertAlmostEqual(f(40e-6)/f(20e-6),math.exp(-1))
    def test_slab_thickness_average(self):
        d,L,T,lam=20e-6,1e-3,1e-2,20e-6
        v=slab_acceleration(d,L,T,lam,spin_proxy(),HISTORICAL_G)
        ref=quad(lambda u: math.exp(-u),0,T/lam,epsabs=1e-12)[0]/(T/lam)*slab_acceleration(d,L,1e-15,lam,spin_proxy(),HISTORICAL_G)
        self.assertAlmostEqual(v/ref,1,places=9)
    def test_slab_invalid(self):
        with self.assertRaises(ValueError): slab_acceleration(0,1,1,1,1,1)
    def test_cylinder_quadrature(self):
        for d,r,t in [(1,2,3),(.2,.8,.5),(2,.4,1),(3,10,5)]:
            args=(d*20e-6,r*20e-6,t*20e-6,20e-6,spin_proxy(),HISTORICAL_G)
            v=cylinder_point_acceleration(*args);ref=cylinder_point_independent(*args)
            self.assertAlmostEqual(v/ref,1,places=9)
    def test_cylinder_plane(self):
        args=(20e-6,1e-3,1e-15,20e-6,spin_proxy(),HISTORICAL_G)
        p=slab_acceleration(*args)
        f=cylinder_point_acceleration(args[0],.01,args[1],*args[3:])
        self.assertAlmostEqual(f/p,1,places=9)
    def test_cylinder_vanish(self): self.assertEqual(cylinder_point_acceleration(1,1,1,1,0,1),0)
    def test_casimir_scale(self): self.assertAlmostEqual(casimir(1,1e-7)['energy_J']/casimir(1,2e-7)['energy_J'],8)
    def test_casimir_force(self):
        d=1e-7;h=d*1e-5
        f=-(casimir(1,d+h)['energy_J']-casimir(1,d-h)['energy_J'])/(2*h)
        self.assertAlmostEqual(f/casimir(1,d)['force_N'],1,places=8)
    def test_casimir_mass(self): self.assertLess(casimir(1,1e-7)['mass_equivalent_kg'],0)
    def test_casimir_cycle(self):
        for support in [0,1e-9,-1e-4,1e-3]:
            result=casimir_cycle(1,2e-7,1e-7,support)
            self.assertLess(abs(result['closed_total_change_J']),1e-18)
            self.assertEqual(result['cycle_battery_change_J'],0)
    def test_casimir_bad_gap(self):
        with self.assertRaises(ValueError): casimir(1,-1)
    def test_ssh_topology(self): self.assertEqual((ssh_winding(2,1),ssh_winding(1,2)),(0,1))
    def test_ssh_gap(self):
        with self.assertRaises(ValueError): ssh_winding(1,1)
    def test_ssh_identical_dispersion(self):
        for k in np.linspace(-math.pi/4e-10,math.pi/4e-10,15):
            self.assertEqual(ssh_band(1,2,4e-10,k),ssh_band(2,1,4e-10,k))
    def test_ssh_curvature(self):
        a=4e-10;k=.7/a;h=.001/a
        E=lambda k:ssh_band(1,2,a,k)['energy_eV']*electron_volt
        dd=(E(k+h)-2*E(k)+E(k-h))/h**2
        self.assertAlmostEqual(dd/hbar**2/ssh_band(1,2,a,k)['inverse_mass_kg_inv'],1,places=6)
    def test_ssh_negative_mass(self): self.assertLess(ssh_band(1,2,4e-10,0)['inverse_mass_kg_inv'],0)
    def test_ssh_positive_mass(self): self.assertGreater(ssh_band(1,2,4e-10,math.pi/4e-10)['inverse_mass_kg_inv'],0)
    def test_com_energy(self): self.assertAlmostEqual(com_mass_change(1)*c*c,1)
    def test_invalid_finite(self):
        with self.assertRaises(ValueError): com_mass_change(float('nan'))


def casimir_static_stress(area,gap,material_energy_J,beta,axis='z'):
    """Stationary ideal plates with a symbolic integrated support stress.

    z is normal. Laue condition requires integrated total spatial stress zero.
    Material energy includes plates/supports/accumulator, in their rest frame.
    DEC necessary condition only; no local material stress solution is claimed.
    Boost sign convention: apparatus moves with velocity +beta*c along axis.
    """
    positive(material_energy_J)
    finite(beta)
    if abs(beta)>=1 or axis not in ('x','y','z'): raise ValueError('invalid boost')
    E=casimir(area,gap)['energy_J']
    stresses={'x':-E,'y':-E,'z':3*E}
    support={key:-value for key,value in stresses.items()}
    if material_energy_J < max(map(abs,support.values())):
        raise ValueError('material energy violates necessary integrated dominant-energy condition')
    total=math.fsum([material_energy_J,E])
    gamma=1/math.sqrt((1-beta)*(1+beta))
    def boost(e,s): return gamma*(e+beta**2*s),gamma*beta*(e+s)
    e1,p1=boost(E,stresses[axis]);e2,p2=boost(material_energy_J,support[axis])
    return {'casimir_integrated_stress_J':stresses,'required_material_stress_J':support,
            'rest_energy_J':total,'energy_J':math.fsum([e1,e2]),'momentum_times_c_J':math.fsum([p1,p2]),
            'expected_energy_J':gamma*total,'expected_momentum_times_c_J':gamma*beta*total,
            'vacuum_only_energy_J':e1,'vacuum_only_momentum_times_c_J':p1,
            'minimum_material_energy_DEC_necessary_J':max(map(abs,support.values()))}

class StressTests(unittest.TestCase):
    def test_static_stress_axes(self):
        for axis in ['x','y','z']:
            r=casimir_static_stress(1,1e-7,1e-5,.6,axis)
            self.assertAlmostEqual(r['energy_J']/r['expected_energy_J'],1,places=14)
            self.assertAlmostEqual(r['momentum_times_c_J']/r['expected_momentum_times_c_J'],1,places=14)
            for k,v in r['casimir_integrated_stress_J'].items(): self.assertEqual(v+r['required_material_stress_J'][k],0)
    def test_vacuum_not_closed(self):
        r=casimir_static_stress(1,1e-7,1e-5,.6)
        E=casimir(1,1e-7)['energy_J']
        self.assertAlmostEqual(r['vacuum_only_momentum_times_c_J']/(1.25*.6*E),4)
    def test_dec_necessary(self):
        with self.assertRaises(ValueError): casimir_static_stress(1,1e-7,1e-8,.2)
    def test_boost_reversal(self):
        p=casimir_static_stress(1,1e-7,1e-5,.8)
        n=casimir_static_stress(1,1e-7,1e-5,-.8)
        self.assertEqual(p['energy_J'],n['energy_J']);self.assertEqual(p['momentum_times_c_J'],-n['momentum_times_c_J'])
    def test_zero_boost(self):
        r=casimir_static_stress(1,1e-7,1e-5,0)
        self.assertEqual(r['momentum_times_c_J'],0);self.assertEqual(r['rest_energy_J'],r['energy_J'])
