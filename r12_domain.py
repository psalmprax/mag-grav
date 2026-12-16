"""Sound conservative interval certificates on closed rational coordinate boxes.
Restricted to rational arithmetic and integer powers; no general domain solver.
"""
import sympy as s
import unittest

class Uncertified(ValueError): pass

def mul(a,b):
    v=[x*y for x in a for y in b]; return min(v),max(v)

def _interval(expr,box):
    e=s.sympify(expr)
    if e.is_Rational is True: return e,e
    if e.is_Symbol and e in box: return box[e]
    if e.is_Add:
        a=[_interval(i,box) for i in e.args]; return sum(i[0] for i in a),sum(i[1] for i in a)
    if e.is_Mul:
        out=(s.S.One,s.S.One)
        for i in e.args: out=mul(out,_interval(i,box))
        return out
    if e.is_Pow and e.exp.is_Integer is True:
        lo,hi=_interval(e.base,box); n=int(e.exp)
        if n<0:
            if lo<=0<=hi: raise Uncertified('possible pole')
            lo,hi=1/hi,1/lo; n=-n
        if n==0: return s.S.One,s.S.One
        if n%2: return lo**n,hi**n
        return (0 if lo<=0<=hi else min(lo**n,hi**n)),max(lo**n,hi**n)
    raise Uncertified('unsupported expression or unbounded symbol')

def checked_box(box):
    out={}
    for key,v in box.items():
        if not isinstance(key,s.Symbol) or key.is_real is False or len(v)!=2: raise ValueError('real symbol and two bounds required')
        a,b=map(s.sympify,v)
        if a.is_Rational is not True or b.is_Rational is not True or a>=b: raise ValueError('ordered exact rational endpoints required')
        # Restrict assumptions to ordinary real/unknown symbols, or a compatible
        # sign assumption; exclude discrete or special algebraic domains.
        if key.is_zero is True or key.is_finite is False or key.is_integer is True or key.is_rational is True or key.is_irrational is True or key.is_noninteger is True or key.is_transcendental is True:
            raise ValueError('continuous real coordinates required')
        if (key.is_positive is True and a<=0) or (key.is_negative is True and b>=0) or (key.is_nonnegative is True and a<0) or (key.is_nonpositive is True and b>0) or (key.is_nonzero is True and a<=0<=b):
            raise ValueError('box contradicts symbol assumptions')
        out[key]=(a,b)
    return out

def interval(expr,box):
    return _interval(expr,checked_box(box))

def certify_metric(metric,box,transform=None):
    g=s.Matrix(metric); box=checked_box(box); P=s.eye(4) if transform is None else s.Matrix(transform)
    if g.shape!=(4,4) or g!=g.T: raise ValueError('symmetric 4x4 metric required')
    if P.shape!=(4,4) or any(v.is_Rational is not True for v in P) or P.det()==0: raise ValueError('invertible rational basis transform required')
    try:
        for e in g: _interval(e,box) # check original entries before simplifying determinants
        h=P.T*g*P
        bounds=[_interval(s.factor(h[:n,:n].det()),box) for n in range(1,5)]
    except Uncertified as e: return dict(domain_certified=False,reason=str(e),minor_bounds=[])
    # Sylvester LDL^T with negative first pivot, three positive subsequent pivots.
    # For -+++ all four leading minors are strictly negative in that basis.
    ok=all(b<0 for a,b in bounds)
    return dict(domain_certified=ok,reason='strict negative leading minors' if ok else 'inconclusive minor signs',minor_bounds=bounds)

class Tests(unittest.TestCase):
    def setUp(self): self.x=s.Symbol('x',real=True); self.y=s.Symbol('y',real=True)
    def test_flat(self): self.assertTrue(certify_metric(s.diag(-1,1,1,1),{})['domain_certified'])
    def test_positive_range(self): self.assertTrue(certify_metric(s.diag(-1,self.x,1,1),{self.x:(1,2)})['domain_certified'])
    def test_signature_change(self): self.assertFalse(certify_metric(s.diag(-1,self.x,1,1),{self.x:(-1,2)})['domain_certified'])
    def test_wrong_signature(self): self.assertFalse(certify_metric(s.diag(-1,-1,-1,1),{})['domain_certified'])
    def test_null_basis(self):
        g=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]]); P=s.eye(4); P[1,0]=1
        self.assertFalse(certify_metric(g,{})['domain_certified']); self.assertTrue(certify_metric(g,{},P)['domain_certified'])
    def test_pole(self): self.assertFalse(certify_metric(s.diag(-1,1/self.x,1,1),{self.x:(-1,1)})['domain_certified'])
    def test_schwarzschild_reduced(self):
        # t,r,y,z patch with constant angular factor (not Schwarzschild solution).
        f=1-2/self.x
        self.assertTrue(certify_metric(s.diag(-f,1/f,self.x**2,self.x**2),{self.x:(3,4)})['domain_certified'])
    def test_unknown_symbol(self): self.assertFalse(certify_metric(s.diag(-1,self.x,1,1),{})['domain_certified'])
    def test_transcendental(self): self.assertFalse(certify_metric(s.diag(-1,s.exp(self.x),1,1),{self.x:(0,1)})['domain_certified'])
    def test_bad_inputs(self):
        with self.assertRaises(ValueError): certify_metric(s.eye(4),{self.x:(1.,2.)})
        with self.assertRaises(ValueError): certify_metric(s.eye(4),{},s.zeros(4))
    def test_even_power(self): self.assertEqual(interval(self.x**2,{self.x:(-2,1)}),(0,4))
    def test_reciprocal_negative(self): self.assertEqual(interval(1/self.x,{self.x:(s.Integer(-2),s.Integer(-1))}),(-1,-s.Rational(1,2)))
    def test_planar_shift(self):
        from r09_covariant import planar_shift
        self.assertTrue(certify_metric(planar_shift(self.y,self.y),{self.y:(s.Rational(-1,2),s.Rational(1,2))})['domain_certified'])
    def test_python_integer_reciprocal(self): self.assertEqual(interval(1/self.x,{self.x:(2,3)}),(s.Rational(1,3),s.Rational(1,2)))
    def test_assumptions(self):
        p=s.Symbol("p",positive=True)
        with self.assertRaises(ValueError): interval(p,{p:(-2,-1)})
    def test_degenerate_endpoint(self): self.assertFalse(certify_metric(s.diag(-1,self.x,1,1),{self.x:(0,1)})['domain_certified'])
