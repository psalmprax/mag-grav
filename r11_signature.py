"""Exact pointwise metric inertia for rational symmetric matrices.
A certificate at one point does not certify a coordinate patch or global spacetime.
"""
import sympy as s
import unittest

def inertia(matrix):
    A=s.Matrix(matrix)
    if A.rows!=A.cols or A!=A.T or any(v.is_Rational is not True for v in A): raise ValueError('exact rational symmetric matrix required')
    pos=neg=zero=0
    while A.rows:
        n=A.rows
        p=next((i for i in range(n) if A[i,i]!=0),None)
        if p is None:
            pair=next(((i,j) for i in range(n) for j in range(i+1,n) if A[i,j]!=0),None)
            if pair is None: zero+=n; break
            i,j=pair
            # Replace basis vector i with e_i+e_j; diagonal pivot is 2*Aij.
            P=s.eye(n); P[j,i]=1; A=P.T*A*P; p=i
        ix=[p]+[i for i in range(n) if i!=p]; A=A.extract(ix,ix); d=A[0,0]
        if d>0: pos+=1
        else: neg+=1
        A=A[1:,1:]-A[1:,0:1]*A[0:1,1:]/d
    return neg,zero,pos

def point_signature(metric,substitutions=None):
    g=s.Matrix(metric).subs(substitutions or {},simultaneous=True)
    if g.shape!=(4,4): raise ValueError('4D metric required')
    result=inertia(g)
    return dict(inertia=result,lorentzian=result==(1,0,3),point_certified=True,domain_certified=False)

def reject_known_bad_constant(g):
    if any(v.is_real is False for v in g): raise ValueError('metric contains nonreal entry')
    if all(v.is_Rational is True for v in g):
        if not point_signature(g)['lorentzian']: raise ValueError('wrong metric signature or degeneracy')
    elif not g.free_symbols and all(v.is_real is True for v in g):
        ev=g.eigenvals()
        if all(v.is_real is True and v.is_zero is not None and (v.is_zero or v.is_negative is not None) for v in ev):
            sig=(sum(n for v,n in ev.items() if v.is_negative),sum(n for v,n in ev.items() if v.is_zero),sum(n for v,n in ev.items() if v.is_positive))
            if sig!=(1,0,3): raise ValueError('wrong metric signature or degeneracy')

class Tests(unittest.TestCase):
    def test_flat(self): self.assertEqual(inertia(s.diag(-1,1,1,1)),(1,0,3))
    def test_wrong(self): self.assertFalse(point_signature(s.diag(-1,-1,-1,1))['lorentzian'])
    def test_null_coordinates(self):
        g=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
        self.assertTrue(point_signature(g)['lorentzian'])
    def test_singular(self): self.assertEqual(inertia(s.diag(-1,1,0,0)),(1,2,1))
    def test_congruence(self):
        P=s.Matrix([[1,2,0,0],[0,1,3,0],[0,0,1,4],[0,0,0,1]])
        self.assertTrue(point_signature(P.T*s.diag(-1,1,1,1)*P)['lorentzian'])
    def test_symbolic_point(self):
        x=s.Symbol('x'); g=s.diag(-1,x,1,1)
        self.assertTrue(point_signature(g,{x:2})['lorentzian']); self.assertFalse(point_signature(g,{x:-1})['lorentzian']); self.assertFalse(point_signature(g,{x:2})['domain_certified'])
        with self.assertRaises(ValueError): point_signature(g)
    def test_complex(self):
        with self.assertRaises(ValueError): reject_known_bad_constant(s.diag(-1,s.I,1,1))
    def test_geometry_reject(self):
        from r09_covariant import geometry
        for g in (s.eye(4),s.diag(-1,-1,-1,1),s.diag(-1,s.I,1,1)):
            with self.assertRaises(ValueError): geometry(g,s.symbols('t x y z'))
    def test_geometry_offdiagonal(self):
        from r09_covariant import geometry
        g=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
        self.assertEqual(geometry(g,s.symbols('t x y z'))['einstein'],s.zeros(4))
    def test_nonrational(self):
        with self.assertRaises(ValueError): inertia(s.diag(-1,1.0,1,1))
