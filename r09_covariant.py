"""Symbolic local inverse metric geometry, geometrized units G=c=1.
Signature (-,+,+,+) assumed by caller; coordinate patches must be nonsingular.
Prescribed metric, NOT forward Einstein-matter evolution or physical source proof.
"""
import sympy as s
import unittest
from r11_signature import reject_known_bad_constant

def geometry(g,coords):
    x=tuple(coords); g=s.Matrix(g); n=4
    if len(x)!=n or len(set(x))!=n or not all(isinstance(t,s.Symbol) for t in x) or g.shape!=(n,n) or g!=g.T: raise ValueError('symmetric 4x4 metric and distinct coordinates required')
    reject_known_bad_constant(g)
    if s.simplify(g.det())==0: raise ValueError('degenerate metric')
    inv=g.inv().applyfunc(s.simplify)
    dg=[[[s.diff(g[i,j],x[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    C=[[[s.simplify(sum(inv[a,b]*(dg[b][j][i]+dg[b][i][j]-dg[i][j][b]) for b in range(n))/2) for j in range(n)] for i in range(n)] for a in range(n)]
    R=s.Matrix(n,n,lambda i,j:s.simplify(sum(s.diff(C[k][i][j],x[k])-s.diff(C[k][i][k],x[j])+sum(C[k][k][l]*C[l][i][j]-C[k][j][l]*C[l][i][k] for l in range(n)) for k in range(n))))
    scalar=s.simplify(s.trace(inv*R)); G=(R-g*scalar/2).applyfunc(s.simplify)
    return dict(metric=g,inverse=inv,connection=C,ricci=R,scalar=scalar,einstein=G,required_T=G/(8*s.pi),coords=x)

def divergence(result):
    """Covariant divergence ∇_a G^a_b, independent contraction."""
    m=result['inverse']*result['einstein']; C=result['connection']; x=result['coords']
    return s.Matrix([s.simplify(sum(s.diff(m[a,b],x[a])+sum(C[a][a][k]*m[k,b]-C[k][a][b]*m[a,k] for k in range(4)) for a in range(4))) for b in range(4)])

def planar_shift(b,y):
    # ds²=-dt²+(dx-b(y)dt)²+dy²+dz²
    return s.Matrix([[b*b-1,-b,0,0],[-b,1,0,0],[0,0,1,0],[0,0,0,1]])

class Tests(unittest.TestCase):
    def test_flat(self):
        x=s.symbols('t x y z'); self.assertEqual(geometry(s.diag(-1,1,1,1),x)['einstein'],s.zeros(4))
    def test_spherical_flat(self):
        t,r,th,p=s.symbols('t r theta phi',positive=True); self.assertEqual(geometry(s.diag(-1,1,r*r,r*r*s.sin(th)**2),(t,r,th,p))['ricci'],s.zeros(4))
    def test_schwarzschild(self):
        t,r,th,p,M=s.symbols('t r theta phi M',positive=True); f=1-2*M/r
        self.assertEqual(geometry(s.diag(-f,1/f,r*r,r*r*s.sin(th)**2),(t,r,th,p))['ricci'],s.zeros(4))
    def test_reissner_nordstrom(self):
        t,r,th,p,M,Q=s.symbols('t r theta phi M Q',positive=True); f=1-2*M/r+Q**2/r**2
        q=geometry(s.diag(-f,1/f,r*r,r*r*s.sin(th)**2),(t,r,th,p)); mixed=(q['inverse']*q['einstein']).applyfunc(s.simplify)
        self.assertEqual((mixed-s.diag(-1,-1,1,1)*Q**2/r**4).applyfunc(s.simplify),s.zeros(4))
        self.assertEqual(divergence(q),s.zeros(4,1))
    def test_flrw(self):
        t,x,y,z=s.symbols('t x y z'); a=s.Function('a')(t); r=geometry(s.diag(-1,a*a,a*a,a*a),(t,x,y,z)); self.assertEqual(s.simplify(r['einstein'][0,0]-3*(s.diff(a,t)/a)**2),0); self.assertEqual(s.simplify(r['einstein'][1,1]+2*a*s.diff(a,t,2)+s.diff(a,t)**2),0); self.assertEqual(divergence(r),s.zeros(4,1))
    def test_shift(self):
        t,x,y,z=s.symbols('t x y z'); b=s.Function('b')(y); r=geometry(planar_shift(b,y),(t,x,y,z)); n=s.Matrix([1,b,0,0]); rho=(n.T*r['required_T']*n)[0]; self.assertEqual(s.simplify(rho+s.diff(b,y)**2/(32*s.pi)),0); self.assertEqual(divergence(r),s.zeros(4,1))
    def test_constant_shift(self):
        x=s.symbols('t x y z'); self.assertEqual(geometry(planar_shift(s.Rational(1,2),x[2]),x)['einstein'],s.zeros(4))
    def test_invalid(self):
        with self.assertRaises(ValueError): geometry(s.zeros(4),s.symbols('t x y z'))
