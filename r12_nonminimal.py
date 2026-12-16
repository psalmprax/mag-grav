"""Local scalar-tensor inverse verifier. G=c=1, -+++.
Action A(phi) R/(16 pi) - (grad phi)^2/2 - V - f F^2/(16 pi).
No global existence, matter coupling or stability claim.
"""
import unittest
import sympy as s
from r09_covariant import geometry, planar_shift
from r11_scalar_action import verify, divergence_mixed, null_energy
from r10_maxwell import rn


def verify_nonminimal(g, coords, F, phi, p, A, f=1, V=0):
    coords=tuple(coords); g=s.Matrix(g); F=s.Matrix(F); phi=s.sympify(phi); A=s.sympify(A)
    if not isinstance(p,s.Symbol) or p in coords or A.free_symbols & set(coords):
        raise ValueError('distinct scalar placeholder and coordinate-independent coupling required')
    if A.has(s.zoo,s.nan,s.oo,-s.oo) or A.is_real is False:
        raise ValueError('invalid curvature coupling')
    r=geometry(g,coords); base=verify(g,coords,F,phi,p,f,V)
    a=s.simplify(A.subs(p,phi)); C=r['connection']; inv=r['inverse']; x=r['coords']
    if a.has(s.zoo,s.nan,s.oo,-s.oo) or a.is_real is False:
        raise ValueError('singular or nonreal curvature coupling')
    da=s.Matrix([a.diff(q) for q in x]); grad=s.Matrix([phi.diff(q) for q in x])
    hess=s.Matrix(4,4,lambda i,j:s.simplify(a.diff(x[i],x[j])-sum(C[k][i][j]*da[k] for k in range(4))))
    box=s.simplify(s.trace(inv*hess))
    E=(a*r['einstein']+g*box-hess-8*s.pi*base['stress']).applyfunc(s.simplify)
    scalar=s.simplify(base['scalar_residual']+A.diff(p).subs(p,phi)*r['scalar']/(16*s.pi))
    M=base['maxwell_residual']; closed=all(v==0 for v in base['closure'].values())
    # Off-shell identity: div E = -8 pi scalar_residual dphi - 2 F M, if dF=0.
    identity=(divergence_mixed(E,r)+8*s.pi*scalar*grad+2*F*M).applyfunc(s.simplify) if closed else None
    # Only local algebraic signs, not full stability or a domain certificate.
    kinetic=s.simplify(1/a+3*(A.diff(p).subs(p,phi)/a)**2/(16*s.pi)) if a.is_zero is not True else s.nan
    f0=s.simplify(s.sympify(f).subs(p,phi))
    return dict(einstein_residual=E,scalar_residual=scalar,maxwell_residual=M,closure=base['closure'],
                noether_residual=identity,curvature_coupling=a,einstein_frame_kinetic=kinetic,
                positive_coupling_certified=a.is_positive is True and f0.is_positive is True and kinetic.is_positive is True,
                equations_verified=closed and E==s.zeros(4) and scalar==0 and M==s.zeros(4,1),domain_certified=False)


def planar_curvature_benchmark():
    """For a transverse-only curvature coupling A(y), test a null projection.
    No claim for general metrics or other scalar dependence.
    """
    coords=s.symbols('t x y z',real=True); y=coords[2]
    b=s.Function('b')(y); a=s.Function('A')(y)
    g=planar_shift(b,y); r=geometry(g,coords); C=r['connection']; k=s.Matrix([1,b,0,1])
    H=s.Matrix(4,4,lambda i,j:a.diff(coords[i],coords[j])-sum(C[l][i][j]*a.diff(coords[l]) for l in range(4)))
    return dict(null_norm=s.simplify((k.T*g*k)[0]),hessian_null=s.simplify((k.T*H*k)[0]),ricci_null=s.simplify((k.T*r['ricci']*k)[0]),required_matter_null=s.simplify((k.T*(a*r['ricci']-H)*k)[0]/(8*s.pi)))


class Tests(unittest.TestCase):
    def setUp(self):
        self.coords=s.symbols('t x y z',real=True); self.t,self.x,self.y,self.z=self.coords
        self.p=s.Symbol('p',real=True); self.g=s.diag(-1,1,1,1); self.F=s.zeros(4)
    def test_minimal_limit(self):
        b=verify(self.g,self.coords,self.F,self.x**2,self.p,1+self.p**2,self.p**2)
        q=verify_nonminimal(self.g,self.coords,self.F,self.x**2,self.p,1,1+self.p**2,self.p**2)
        for k in ('einstein_residual','scalar_residual','maxwell_residual'): self.assertEqual(q[k],b[k])
    def test_rn(self):
        q=verify_nonminimal(*rn(),0,self.p,1+self.p**2)
        self.assertTrue(q['equations_verified']); self.assertTrue(q['positive_coupling_certified'])
    def test_offshell_flat(self):
        q=verify_nonminimal(self.g,self.coords,self.F,self.x**2,self.p,1+self.p**2,V=self.p**2)
        self.assertEqual(q['noether_residual'],s.zeros(4,1)); self.assertFalse(q['equations_verified'])
    def test_offshell_curved(self):
        g=s.diag(-1,*([s.exp(2*self.t)]*3))
        q=verify_nonminimal(g,self.coords,self.F,self.t,self.p,1+self.p**2,V=self.p**2)
        self.assertEqual(q['noether_residual'],s.zeros(4,1))
        self.assertEqual(q['scalar_residual'], -3-2*self.t+3*self.t/(2*s.pi))
    def test_offshell_em(self):
        F=s.zeros(4); F[0,1]=self.x; F[1,0]=-self.x
        q=verify_nonminimal(self.g,self.coords,F,self.x**2,self.p,1+self.p**2,1+self.p**2,self.p**2)
        self.assertEqual(q['noether_residual'],s.zeros(4,1))
    def test_null_stealth_local(self):
        q=verify_nonminimal(self.g,self.coords,self.F,self.t-self.z,self.p,1-4*s.pi*self.p**2)
        self.assertTrue(q['equations_verified']); self.assertFalse(q['domain_certified']); self.assertFalse(q['positive_coupling_certified'])
    def test_wrong_stealth_coefficient(self):
        self.assertFalse(verify_nonminimal(self.g,self.coords,self.F,self.t-self.z,self.p,1-3*s.pi*self.p**2)['equations_verified'])
    def test_constant_curvature(self):
        g=s.diag(-1,*([s.exp(2*self.t)]*3))
        q=verify_nonminimal(g,self.coords,self.F,0,self.p,1+self.p,V=3/(8*s.pi)+3*self.p/(4*s.pi))
        self.assertTrue(q['equations_verified'])
    def test_kinetic(self):
        q=verify_nonminimal(self.g,self.coords,self.F,0,self.p,1+self.p)
        self.assertEqual(s.simplify(q['einstein_frame_kinetic']-1-3/(16*s.pi)),0); self.assertTrue(q['positive_coupling_certified'])
    def test_bad_sign_not_certified(self):
        for A,f in ((-1,1),(0,1),(1,-1),(1,0)):
            self.assertFalse(verify_nonminimal(self.g,self.coords,self.F,0,self.p,A,f)['positive_coupling_certified'])
    def test_invalid_coupling(self):
        with self.assertRaises(ValueError): verify_nonminimal(self.g,self.coords,self.F,0,self.p,1+self.x)
        with self.assertRaises(ValueError): verify_nonminimal(self.g,self.coords,self.F,0,self.p,1/self.p)

    def test_planar_nonminimal_null(self):
        q=planar_curvature_benchmark(); y=s.Symbol('y',real=True); b=s.Function('b')(y); a=s.Function('A')(y)
        self.assertEqual(q['null_norm'],0); self.assertEqual(q['hessian_null'],0)
        self.assertEqual(q['required_matter_null'],-a*b.diff(y)**2/(16*s.pi))
    def test_planar_constant_shift(self):
        q=planar_curvature_benchmark(); y=s.Symbol('y',real=True); b=s.Function('b')(y)
        self.assertEqual(q['required_matter_null'].subs(b,s.Integer(2)).doit(),0)
