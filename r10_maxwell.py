"""Covariant Maxwell differential and Einstein-source verification, G=c=1, Gaussian units.
Local symbolic checks in caller-supplied real, nonsingular Lorentzian patch.
Not a dynamical solver, global existence proof or material constitutive model.
"""
import sympy as s
from itertools import combinations
from r09_covariant import geometry
from r11_signature import reject_known_bad_constant
import unittest

def maxwell(g,coords,F):
    g=s.Matrix(g); F=s.Matrix(F); x=tuple(coords)
    if g.shape!=(4,4) or F.shape!=(4,4) or len(x)!=4 or len(set(x))!=4 or not all(isinstance(t,s.Symbol) for t in x) or g!=g.T or (F+F.T).applyfunc(s.simplify)!=s.zeros(4): raise ValueError('invalid metric, coordinates or 2-form')
    determinant=s.simplify(g.det())
    if determinant==0 or determinant.is_positive is True: raise ValueError('non-Lorentzian determinant or degenerate metric')
    reject_known_bad_constant(g)
    # Negative determinant is necessary, not sufficient for (-,+,+,+).
    inv=g.inv().applyfunc(s.simplify); upper=(inv*F*inv).applyfunc(s.simplify)
    invariant=s.simplify(sum(F[i,j]*upper[i,j] for i in range(4) for j in range(4)))
    T=((F*inv*F.T-g*invariant/4)/(4*s.pi)).applyfunc(s.simplify)
    # divergence using d log(sqrt(-g)) = (d det g)/(2 det g), no square-root branch.
    div=s.Matrix([s.simplify(sum(s.diff(upper[i,j],x[i])+upper[i,j]*s.diff(determinant,x[i])/(2*determinant) for i in range(4))) for j in range(4)])
    closure={ijk:s.simplify(s.diff(F[ijk[1],ijk[2]],x[ijk[0]])+s.diff(F[ijk[2],ijk[0]],x[ijk[1]])+s.diff(F[ijk[0],ijk[1]],x[ijk[2]])) for ijk in combinations(range(4),3)}
    return dict(stress=T,divergence=div,closure=closure,invariant=invariant)

def verify_electrovac(g,coords,F):
    m=maxwell(g,coords,F); r=geometry(g,coords)
    residual=(r['einstein']-8*s.pi*m['stress']).applyfunc(s.simplify)
    # Exact symbolic zeros only; nonzero or undecidable expressions are not certified.
    return dict(einstein_residual=residual,maxwell_residual=m['divergence'],closure=m['closure'],
                equations_verified=residual==s.zeros(4) and m['divergence']==s.zeros(4,1) and all(v==0 for v in m['closure'].values()),
                domain_certified=False)

def rn():
    t,r,theta,phi,M,Q=s.symbols('t r theta phi M Q',positive=True)
    f=1-2*M/r+Q**2/r**2; g=s.diag(-f,1/f,r*r,r*r*s.sin(theta)**2); F=s.zeros(4); F[0,1]=Q/r**2; F[1,0]=-F[0,1]
    return g,(t,r,theta,phi),F

class Tests(unittest.TestCase):
    def test_vacuum(self): self.assertTrue(verify_electrovac(s.diag(-1,1,1,1),s.symbols('t x y z'),s.zeros(4))['equations_verified'])
    def test_rn(self): self.assertTrue(verify_electrovac(*rn())['equations_verified'])
    def test_rn_wrong_amplitude(self):
        g,x,F=rn(); self.assertFalse(verify_electrovac(g,x,2*F)['equations_verified'])
    def test_rn_wrong_radial(self):
        g,x,F=rn(); self.assertNotEqual(maxwell(g,x,F*x[1])['divergence'],s.zeros(4,1))
    def test_flat_uniform(self):
        F=s.zeros(4); F[0,1]=1; F[1,0]=-1; m=maxwell(s.diag(-1,1,1,1),s.symbols('t x y z'),F)
        self.assertEqual(m['stress'],s.diag(1,-1,1,1)/(8*s.pi)); self.assertEqual(m['divergence'],s.zeros(4,1))
        self.assertFalse(verify_electrovac(s.diag(-1,1,1,1),s.symbols('t x y z'),F)['equations_verified'])
    def test_nonclosed(self):
        x=s.symbols('t x y z'); F=s.zeros(4); F[1,2]=x[3]; F[2,1]=-x[3]
        self.assertEqual(maxwell(s.diag(-1,1,1,1),x,F)['closure'][(1,2,3)],1)
    def test_plane_wave(self):
        t,x,y,z=s.symbols('t x y z'); f=s.Function('f')(t-z); F=s.zeros(4); F[0,1]=f; F[1,0]=-f; F[3,1]=-f; F[1,3]=f
        m=maxwell(s.diag(-1,1,1,1),(t,x,y,z),F); self.assertEqual(m['invariant'],0); self.assertEqual(m['divergence'],s.zeros(4,1)); self.assertTrue(all(v==0 for v in m['closure'].values()))
    def test_invalid(self):
        with self.assertRaises(ValueError): maxwell(s.eye(4),s.symbols('t x y z'),s.zeros(4))
        with self.assertRaises(ValueError): maxwell(s.diag(-1,1,1,1),s.symbols('t x y z'),s.eye(4))
    def test_domain_not_certified(self): self.assertFalse(verify_electrovac(*rn())['domain_certified'])

    def test_wrong_signature(self):
        with self.assertRaises(ValueError): verify_electrovac(s.diag(-1,-1,-1,1),s.symbols('t x y z'),s.zeros(4))
    def test_melvin(self):
        t,r,z,p,B=s.symbols('t r z phi B',positive=True); L=1+B**2*r**2/4
        g=s.diag(-L**2,L**2,L**2,r*r/L**2); F=s.zeros(4); F[1,3]=B*r/L**2; F[3,1]=-F[1,3]
        self.assertTrue(verify_electrovac(g,(t,r,z,p),F)['equations_verified'])
    def test_melvin_wrong_field(self):
        t,r,z,p,B=s.symbols('t r z phi B',positive=True); L=1+B**2*r**2/4
        g=s.diag(-L**2,L**2,L**2,r*r/L**2); F=s.zeros(4); F[1,3]=B*r; F[3,1]=-F[1,3]
        self.assertFalse(verify_electrovac(g,(t,r,z,p),F)['equations_verified'])
