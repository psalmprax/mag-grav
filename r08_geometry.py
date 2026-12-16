"""Restricted Alcubierre radial-profile optimization and classical vacuum EM source screen.
No full field-equation solver or source construction. Negative volume integral != ADM energy.
"""
import numpy as np
from scipy.constants import c,G,epsilon_0,mu_0
from scipy.integrate import quad
from r07_warp import radial_integral
import unittest

def lower_bound(R,d):
    radial_integral(R,d) # validation
    return R*(R+d)/d

def tapered_integral(R,d,edge):
    """C2 profile f'=-C*t(u)/r^2, t smoothstep taper near both edges."""
    lower_bound(R,d)
    if not np.isfinite(edge) or not 0<edge<=.5: raise ValueError('edge in (0,.5]')
    def t(u):
        x=min(u,1-u)/edge
        return 1. if x>=1 else x*x*(3-2*x)
    def integ(power): return quad(lambda u:d*t(u)**power/(R+d*u)**2,0,1,points=sorted(set([edge,1-edge])),epsabs=1e-13,epsrel=1e-12)[0]
    return integ(2)/integ(1)**2

def energy_magnitude(integral,v):
    if not np.isfinite([integral,v]).all() or integral<=0: raise ValueError('invalid integral or speed')
    return c*c*v*v*integral/(12*G)

def em_tensor(E,B):
    """Covariant T in local orthonormal frame (-,+,+,+), x0=ct; SI J/m^3."""
    E=np.asarray(E,float); B=np.asarray(B,float)
    if E.shape!=(3,) or B.shape!=(3,) or not np.isfinite(E).all() or not np.isfinite(B).all(): raise ValueError('finite 3-vectors required')
    u=(epsilon_0*(E@E)+(B@B)/mu_0)/2
    flux=np.cross(E,B)/(mu_0*c)
    T=np.zeros((4,4)); T[0,0]=u; T[0,1:]=T[1:,0]=-flux
    T[1:,1:]=u*np.eye(3)-epsilon_0*np.outer(E,E)-np.outer(B,B)/mu_0
    if not np.isfinite(T).all(): raise ValueError('field overflow')
    return T

def alcubierre_density(R,d,v,r,theta):
    """Local Eulerian energy density (J/m^3) for the R0.7 quintic profile."""
    lower_bound(R,d)
    if not np.isfinite([v,r,theta]).all() or r<0: raise ValueError('invalid coordinates or speed')
    if not R<r<R+d: return 0.
    x=(r-R)/d; fp=-30*x*x*(1-x)**2/d
    return -c*c*v*v*fp*fp*np.sin(theta)**2/(32*np.pi*G)

def screen_eulerian_density(required):
    if not np.isfinite(required): raise ValueError('finite density required')
    return 'incompatible_with_classical_vacuum_EM' if required<0 else 'not_excluded_by_density_alone'

class Tests(unittest.TestCase):
    def test_bound(self):
        for R,d in ((2,.5),(1,3),(.1,.2)):
            self.assertGreater(radial_integral(R,d),lower_bound(R,d))
            for e in (.5,.1,.01): self.assertGreater(tapered_integral(R,d,e),lower_bound(R,d))
    def test_approaches_bound(self): self.assertLess(tapered_integral(2,.5,.001)/lower_bound(2,.5)-1,.002)
    def test_improvement(self): self.assertLess(tapered_integral(2,.5,.05),radial_integral(2,.5))
    def test_scale(self): self.assertAlmostEqual(tapered_integral(4,1,.05)/tapered_integral(2,.5,.05),2)
    def test_em_magnetic(self):
        T=em_tensor([0,0,0],[0,0,10]); self.assertAlmostEqual(T[0,0],100/(2*mu_0)); self.assertAlmostEqual(T[3,3],-T[0,0]); self.assertAlmostEqual(-T[0,0]+np.trace(T[1:,1:]),0)
    def test_em_null(self):
        T=em_tensor([1e7,0,0],[0,.2,0]); rng=np.random.default_rng(42)
        for n in rng.normal(size=(100,3)):
            k=np.r_[1,n/np.linalg.norm(n)]; self.assertGreaterEqual(k@T@k,-1e-9*T[0,0])
    def test_screen(self): self.assertEqual(screen_eulerian_density(-1),'incompatible_with_classical_vacuum_EM'); self.assertEqual(screen_eulerian_density(1),'not_excluded_by_density_alone')
    def test_density_integral(self):
        R,d,v=2,.5,100
        result=2*np.pi*quad(lambda r: r*r*quad(lambda th: alcubierre_density(R,d,v,r,th)*np.sin(th),0,np.pi)[0],R,R+d)[0]
        self.assertAlmostEqual(result/(-energy_magnitude(radial_integral(R,d),v)),1,places=12)
    def test_density_rejection(self):
        self.assertEqual(alcubierre_density(2,.5,100,1,np.pi/2),0)
        self.assertEqual(screen_eulerian_density(alcubierre_density(2,.5,100,2.25,np.pi/2)),'incompatible_with_classical_vacuum_EM')
    def test_invalid(self):
        for e in (0,-1,.6,float('nan')):
            with self.assertRaises(ValueError): tapered_integral(2,.5,e)
        with self.assertRaises(ValueError): em_tensor([1,2],[0,0,0])
