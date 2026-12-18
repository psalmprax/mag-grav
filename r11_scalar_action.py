"""Local inverse Einstein-Maxwell-scalar verification, G=c=1, signature -+++.
Action density: R/(16 pi) - (dphi)^2/2 - V(phi) - f(phi) F^2/(16 pi).
Assumes a real nonsingular Lorentzian patch, does not certify global solutions.
"""
import sympy as s
from r09_covariant import geometry, planar_shift
from r10_maxwell import maxwell, rn
import unittest

def divergence_mixed(T,r):
    m=r['inverse']*T; C=r['connection']; x=r['coords']
    return s.Matrix([s.simplify(sum(s.diff(m[a,b],x[a])+sum(C[a][a][k]*m[k,b]-C[k][a][b]*m[a,k] for k in range(4)) for a in range(4))) for b in range(4)])

def verify(g,coords,F,phi,field_symbol,coupling,potential):
    if not isinstance(field_symbol,s.Symbol) or field_symbol in coords: raise ValueError('distinct scalar placeholder required')
    g=s.Matrix(g); F=s.Matrix(F); phi=s.sympify(phi); f=s.sympify(coupling); V=s.sympify(potential)
    if (f.free_symbols | V.free_symbols)&set(coords) or phi.has(field_symbol) or F.has(field_symbol) or g.has(field_symbol): raise ValueError('no explicit coordinate-dependent couplings or unbound placeholder')
    r=geometry(g,coords); em=maxwell(g,coords,F); inv=r['inverse']; x=r['coords']
    f0=f.subs(field_symbol,phi); V0=V.subs(field_symbol,phi)
    df=f.diff(field_symbol).subs(field_symbol,phi); dV=V.diff(field_symbol).subs(field_symbol,phi)
    grad=s.Matrix([phi.diff(a) for a in x]); upper=inv*F*inv
    scalar_T=grad*grad.T-g*((grad.T*inv*grad)[0]/2+V0)
    T=(scalar_T+f0*em['stress']).applyfunc(s.simplify)
    determinant=s.simplify(g.det()); gu=inv*grad
    box=s.simplify(sum(gu[i].diff(x[i])+gu[i]*determinant.diff(x[i])/(2*determinant) for i in range(4)))
    scalar=s.simplify(box-dV-df*em['invariant']/(16*s.pi))
    M=(f0*em['divergence']+df*upper.T*grad).applyfunc(s.simplify)
    E=(r['einstein']-8*s.pi*T).applyfunc(s.simplify)
    closed=all(v==0 for v in em['closure'].values())
    # Off-shell diffeomorphism identity for dF=0: div T = scalar*grad + F_ba M^a/(4 pi).
    div=divergence_mixed(T,r)
    identity=(div-scalar*grad-F*M/(4*s.pi)).applyfunc(s.simplify) if closed else None
    return dict(stress=T,scalar_residual=scalar,maxwell_residual=M,einstein_residual=E,closure=em['closure'],noether_residual=identity,
                equations_verified=closed and scalar==0 and M==s.zeros(4,1) and E==s.zeros(4),domain_certified=False)

def null_energy(g,T,k):
    g=s.Matrix(g); T=s.Matrix(T); k=s.Matrix(k)
    if g.shape!=(4,4) or T.shape!=(4,4) or k.shape!=(4,1) or k==s.zeros(4,1) or s.simplify((k.T*g*k)[0])!=0: raise ValueError('nonzero certified null vector required')
    return s.simplify((k.T*T*k)[0])

class Tests(unittest.TestCase):
    def setUp(self): self.x=s.symbols('t x y z',real=True); self.g=s.diag(-1,1,1,1); self.p=s.Symbol('p',real=True)
    def test_rn_branch(self):
        self.assertTrue(verify(*rn(),0,self.p,1+self.p**2,self.p**2)['equations_verified'])
    def test_scalar_free_wave(self):
        t,x,y,z=self.x; q=verify(self.g,self.x,s.zeros(4),s.sin(t-z),self.p,1,0)
        self.assertEqual(q['scalar_residual'],0); self.assertFalse(q['equations_verified']); self.assertEqual(q['noether_residual'],s.zeros(4,1))
    def test_offshell_scalar(self):
        q=verify(self.g,self.x,s.zeros(4),self.x[1]**2,self.p,1,self.p**2)
        self.assertEqual(q['scalar_residual'],2-2*self.x[1]**2); self.assertEqual(q['noether_residual'],s.zeros(4,1))
    def test_coupled_offshell(self):
        t,x,y,z=self.x; F=s.zeros(4); F[0,1]=x; F[1,0]=-x
        q=verify(self.g,self.x,F,x**2,self.p,1+self.p**2,self.p**2)
        self.assertEqual(q['noether_residual'],s.zeros(4,1)); self.assertNotEqual(q['maxwell_residual'],s.zeros(4,1))
    def test_coupled_scalar_sign(self):
        F=s.zeros(4); F[0,1]=1; F[1,0]=-1
        q=verify(self.g,self.x,F,1,self.p,1+self.p**2,0)
        self.assertEqual(q['scalar_residual'],1/(4*s.pi))
    def test_de_sitter_constant_potential(self):
        t,x,y,z=self.x; g=s.diag(-1,*([s.exp(2*t)]*3)); q=verify(g,self.x,s.zeros(4),0,self.p,1,3/(8*s.pi))
        self.assertTrue(q['equations_verified'])
    def test_null_positive(self):
        q=verify(self.g,self.x,s.zeros(4),self.x[0],self.p,1,0)
        self.assertEqual(null_energy(self.g,q['stress'],[1,1,0,0]),1)
    def test_planar_null(self):
        t,x,y,z=self.x; b=s.Function('b')(y); g=planar_shift(b,y); T=geometry(g,self.x)['required_T']
        self.assertEqual(null_energy(g,T,[1,b,0,1]),-s.diff(b,y)**2/(16*s.pi))
    def test_invalid_coupling(self):
        with self.assertRaises(ValueError): verify(self.g,self.x,s.zeros(4),0,self.p,1+self.x[0],0)
    def test_invalid_null(self):
        with self.assertRaises(ValueError): null_energy(self.g,s.zeros(4),[1,0,0,0])
