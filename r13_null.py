"""Integrated null-curvature identity along an affinely parametrized null geodesic.
Polynomial profiles on finite rational intervals; exact sign bounds, numerical integrals.
Assumes the R1.2 field equations and given matter null projection. Not a global warp solver.
"""
import sympy as s
import numpy as np
import warnings
from scipy.integrate import quad, IntegrationWarning
from r12_domain import interval
import unittest

def certify_sign(expr,x,lo,hi,strict,depth=12):
    a,b=interval(expr,{x:(lo,hi)})
    if a>0 if strict else a>=0: return True
    if b<0 or (strict and b<=0) or depth==0: return False
    mid=(lo+hi)/2
    return certify_sign(expr,x,lo,mid,strict,depth-1) and certify_sign(expr,x,mid,hi,strict,depth-1)

def integrated(A,T,x,lo,hi):
    A,T,lo,hi=map(s.sympify,(A,T,lo,hi))
    if not isinstance(x,s.Symbol) or x.is_real is not True or not lo.is_Rational or not hi.is_Rational or lo>=hi: raise ValueError('real coordinate and ordered rational endpoints required')
    for e in (A,T):
        if e.free_symbols-{x} or not e.is_polynomial(x) or any(c.is_Rational is not True for c in s.Poly(e,x).all_coeffs()): raise ValueError('rational polynomials required')
    if not certify_sign(A,x,lo,hi,True): raise ValueError('positive A not certified')
    matter_ok=certify_sign(T,x,lo,hi,False)
    L=A.diff(x)/A; boundary=s.simplify(L.subs(x,hi)-L.subs(x,lo))
    R=(8*s.pi*T+A.diff(x,2))/A
    def integ(e):
        with warnings.catch_warnings():
            warnings.simplefilter('error', IntegrationWarning)
            v,err=quad(s.lambdify(x,e,'numpy'),float(lo),float(hi),epsabs=1e-11,epsrel=1e-11)
        if not np.isfinite(v) or not np.isfinite(err): raise ArithmeticError('nonfinite quadrature')
        return v,err
    direct,err=integ(R); matter,e1=integ(8*s.pi*T/A); square,e2=integ(L**2)
    return dict(boundary=str(boundary),matter_integral=matter,gradient_integral=square,curvature_integral=direct,identity_residual=direct-matter-square-float(boundary),quadrature_error_estimate=err+e1+e2,nonnegative_integral_certified=bool(matter_ok and boundary>=0), matter_nonnegative_certified=matter_ok)

def identity():
    x=s.Symbol('x',real=True); A=s.Function('A')(x)
    return s.simplify(A.diff(x,2)/A-(A.diff(x)/A).diff(x)-(A.diff(x)/A)**2)

class Tests(unittest.TestCase):
    def setUp(self): self.x=s.Symbol('x',real=True)
    def test_identity(self): self.assertEqual(identity(),0)
    def test_constant(self):
        q=integrated(1,0,self.x,0,1); self.assertTrue(q['nonnegative_integral_certified']); self.assertEqual(q['curvature_integral'],0)
    def test_positive_matter(self):
        q=integrated(1,1,self.x,0,1); self.assertAlmostEqual(q['curvature_integral'],8*np.pi); self.assertTrue(q['nonnegative_integral_certified'])
    def test_bump(self):
        x=self.x; q=integrated(1+x*x*(1-x)**2,0,x,0,1); self.assertTrue(q['nonnegative_integral_certified']); self.assertGreater(q['curvature_integral'],0); self.assertLess(abs(q['identity_residual']),1e-10)
    def test_boundary_can_be_negative(self):
        x=self.x; q=integrated(2-x*x,0,x,0,1); self.assertFalse(q['nonnegative_integral_certified']); self.assertLess(q['curvature_integral'],0)
    def test_negative_matter(self): self.assertFalse(integrated(1,-1,self.x,0,1)['nonnegative_integral_certified'])
    def test_pole(self):
        with self.assertRaises(ValueError): integrated(self.x,0,self.x,0,1)
    def test_unsupported(self):
        with self.assertRaises(ValueError): integrated(s.exp(self.x),0,self.x,0,1)
    def test_nonrational(self):
        with self.assertRaises(ValueError): integrated(1+s.pi*self.x,0,self.x,0,1)
    def test_reversed_interval(self):
        with self.assertRaises(ValueError): integrated(1,0,self.x,1,0)

    def test_json_serialization(self):
        import json
        q=integrated(1+self.x**2,0,self.x,0,1)
        self.assertIs(type(q['nonnegative_integral_certified']),bool)
        json.dumps(q,allow_nan=False)
