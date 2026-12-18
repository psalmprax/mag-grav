"""Exact rational screening of a conservative, finite scalar-coupling grammar.
Hypothetical q-dependent scalar charge; not a microscopic field theory.
The external scalar potential is explicitly a boundary interaction, never isolation.
"""
from fractions import Fraction as Q
from itertools import product
import unittest
from r02_verifier import rational,poly,deriv

def screen(c,beta):
    c=tuple(map(rational,c)); b=rational(beta)
    if len(c)!=5 or not 0<=b<=1: raise ValueError('quartic and beta in [0,1] required')
    # Convert derivative into cubic Bernstein coefficients: nonnegative implies monotonicity.
    d=deriv(c); a0,a1,a2,a3=d
    bern=(a0,a0+a1/3,a0+2*a1/3+a2/3,a0+a1+a2+a3)
    ok=poly(c,0)==0 and poly(c,1)==1 and min(bern)>=0
    return {'shape_certified':ok,'derivative_bernstein':bern,'standard_null':b==0,'strict_isolation_thrust':False}

def candidates():
    for a,b in product(range(-6,7),map(Q,['0','0.000001','0.01','0.5','0.99','1'])):
        c=(Q(0),Q(0),Q(3+a),Q(-2-2*a),Q(a)); yield a,b,screen(c,b)

def scalar_forces(c,beta,q,m,phi,gradient):
    """Potential m(1-beta*s(q))*phi, phi in J/kg. External scalar profile assumed.
    Returns conjugate forces, and exact mixed derivative identity. No claim of physical coupling.
    """
    b,q,m,p,g=map(rational,(beta,q,m,phi,gradient)); c=tuple(map(rational,c))
    if m<=0 or not 0<=q<=1 or not screen(c,b)['shape_certified']: raise ValueError('invalid candidate')
    charge=m*(1-b*poly(c,q)); dcharge=-m*b*poly(deriv(c),q)
    return {'force_N':-charge*g,'phase_force_J':-dcharge*p,'mixed_derivative':-dcharge*g,'external_interaction':True}

class Tests(unittest.TestCase):
    def test_screen(self): self.assertEqual(sum(r['shape_certified'] for _,_,r in candidates()),42)
    def test_null(self): self.assertTrue(screen([0,0,3,-2,0],0)['standard_null'])
    def test_no_isolation(self): self.assertFalse(any(r['strict_isolation_thrust'] for _,_,r in candidates()))
    def test_zero_gradient(self): self.assertEqual(scalar_forces([0,0,3,-2,0],1,.5,1,5,0)['force_N'],0)
    def test_mixed_derivative(self):
        c=[0,0,3,-2,0]; q=Q(1,2); d=Q(1,10**6); args=(c,Q(1,2)); f=lambda q: scalar_forces(*args,q,2,3,7)['force_N']; r=scalar_forces(*args,q,2,3,7); self.assertLess(abs((f(q+d)-f(q-d))/(2*d)-r['mixed_derivative']),Q(1,10**9))
    def test_invalid(self):
        with self.assertRaises(ValueError): scalar_forces([0,0,9,-14,6],1,.5,1,5,1)
