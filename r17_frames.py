"""Exact scalar-tensor frame map for restricted spherical evolution, G=c=1.
Jordan action A(phi) R/(16 pi) - (grad phi)^2/2 - U(phi).
Einstein metric g_E=A*g_J. No ordinary matter or Maxwell source included.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from r16_potential import PotentialGrid
from r14_initial_data import Profile

@dataclass(frozen=True)
class FrameGrid(PotentialGrid):
    beta: float=0.5
    def __post_init__(self):
        super().__post_init__()
        if not math.isfinite(self.beta) or abs(self.beta)>1:
            raise ValueError('require finite |beta| <= 1')
    @property
    def c0(self): return 1-3*self.beta**2/(4*math.pi)
    def jordan_scalar(self,chi):
        chi=np.asarray(chi,float)
        if not np.all(np.isfinite(chi)) or np.any(abs(chi)>10): raise ValueError('unsupported canonical field')
        b=self.beta
        x=b*chi
        ratio=np.divide(np.expm1(x),x,out=np.ones_like(x),where=x!=0)
        return math.sqrt(self.c0)*chi*ratio
    def canonical_scalar(self,phi):
        phi=np.asarray(phi,float); b=self.beta
        if not np.all(np.isfinite(phi)): raise ValueError('invalid Jordan field')
        # A conservative precheck avoids overflow on unsupported huge inputs.
        if np.any(abs(phi)>1e6): raise ValueError('unsupported Jordan field')
        x=b*phi/math.sqrt(self.c0)
        if np.any(x<=-1): raise ValueError('outside positive invertible branch')
        ratio=np.divide(np.log1p(x),x,out=np.ones_like(x),where=x!=0)
        chi=phi/math.sqrt(self.c0)*ratio
        if np.any(abs(chi)>10): raise ValueError('unsupported canonical field')
        return chi
    def coupling(self,phi):
        chi=self.canonical_scalar(phi)
        return np.exp(2*self.beta*chi)
    def jordan_potential(self,phi):
        chi=self.canonical_scalar(phi); A=np.exp(2*self.beta*chi)
        return A*A*self.potential(chi)
    def jordan_potential_derivative(self,phi):
        chi=self.canonical_scalar(phi); b=self.beta
        return np.exp(3*b*chi)/math.sqrt(self.c0)*(self.derivative(chi)+4*b*self.potential(chi))
    def jordan_geometry(self,chi,p):
        chi,p,d=self.fields(chi,p); g=self.geometry(chi,p); b=self.beta; r=self.r
        omega=np.exp(-b*chi); R=omega*r; C=g['C']; alpha=g['alpha']; a=g['a']
        rt=-b*R*g['v']*p; rr=omega*(1-b*r*d)
        # Invariant 2 M_MS/R = 1 - g_J^{ab} R_,a R_,b.
        # Expanded form avoids subtracting two nearly equal unit values.
        x=b*r*d; y=b*r*p
        compact=C+(1-C)*(2*x-x*x+y*y)
        return dict(phi=self.jordan_scalar(chi), A=np.exp(2*b*chi),radius=R,
                    alpha=omega*alpha,a=omega*a, radius_t=rt,radius_r=rr,
                    compactness=compact,m_ms=R*compact/2,
                    einstein_mass=g['m'],einstein_compactness=C,
                    phi_t=math.sqrt(self.c0)/omega*g['v']*p,
                    phi_r=math.sqrt(self.c0)/omega*d)
    def evolve_frames(self,amplitude=.03,t_end=.7,cfl=.2):
        # Initial amplitude specifies chi, NOT the Jordan field. This evolves
        # the exactly equivalent Einstein-frame system and maps the final slice.
        z=self.evolve(amplitude,t_end,cfl)
        z['jordan']=self.jordan_geometry(z['q'],z['p'])
        return z

class Tests(unittest.TestCase):
    def test_roundtrip(self):
        for b in (-1,-.5,0,5e-324,1e-310,1e-10,.5,1):
            g=FrameGrid(beta=b); x=np.linspace(-.2,.2,21)
            np.testing.assert_allclose(g.canonical_scalar(g.jordan_scalar(x)),x,atol=2e-16)
    def test_canonical_identity(self):
        for b in (-1,.5,1):
            g=FrameGrid(beta=b); chi=np.linspace(-.2,.2,21); p=g.jordan_scalar(chi); A=g.coupling(p)
            Ap=2*b*np.sqrt(A/g.c0)
            K=1/A+3*(Ap/A)**2/(16*np.pi)
            np.testing.assert_allclose(K*g.c0*A,1,rtol=2e-15)
    def test_potential_transform(self):
        g=FrameGrid(beta=.8,mu=2,lam=10); q=np.linspace(-.1,.1,11); p=g.jordan_scalar(q)
        np.testing.assert_allclose(g.jordan_potential(p)/g.coupling(p)**2,g.potential(q),atol=1e-16)
    def test_potential_derivative(self):
        g=FrameGrid(beta=-.8,mu=2,lam=10); p=np.linspace(-.1,.1,11); h=1e-6
        np.testing.assert_allclose((g.jordan_potential(p+h)-g.jordan_potential(p-h))/(2*h),g.jordan_potential_derivative(p),atol=2e-11)
    def test_minimal_limit(self):
        g=FrameGrid(100,beta=0,mu=2,lam=10); z=g.evolve_frames(.03,.3); j=z['jordan']; a=z['geometry']
        np.testing.assert_array_equal(j['phi'],z['q']); np.testing.assert_allclose(j['m_ms'],a['m'],rtol=3e-16,atol=0); np.testing.assert_array_equal(j['alpha'],a['alpha'])
    def test_vacuum(self):
        z=FrameGrid(80,beta=1).evolve_frames(0,.3); j=z['jordan']; np.testing.assert_array_equal(j['A'],1); np.testing.assert_array_equal(j['m_ms'],0)
    def test_mass_invariant_definition(self):
        g=FrameGrid(200,beta=.8,mu=2,lam=10); j=g.evolve_frames(.04,.4)['jordan']
        exact=1+(j['radius_t']/j['alpha'])**2-(j['radius_r']/j['a'])**2
        np.testing.assert_allclose(j['compactness'],exact,atol=5e-16)
    def test_exterior(self):
        g=FrameGrid(200,beta=1,mu=2,lam=10); z=g.evolve_frames(.04,.3); j=z['jordan']; m=g.r>1.8
        np.testing.assert_array_equal(j['A'][m],1); np.testing.assert_allclose(j['m_ms'][m],z['geometry']['m'][m],atol=1e-17)
    def test_sign_mapping(self):
        a=FrameGrid(80,beta=1).evolve_frames(.03,.3); b=FrameGrid(80,beta=-1).evolve_frames(-.03,.3)
        np.testing.assert_array_equal(a['jordan']['A'],b['jordan']['A']); np.testing.assert_array_equal(a['jordan']['m_ms'],b['jordan']['m_ms']); np.testing.assert_array_equal(a['jordan']['phi'],-b['jordan']['phi'])
    def test_invalid(self):
        for b in (-1.1,1.1,float('nan')):
            with self.assertRaises(ValueError): FrameGrid(beta=b)
        g=FrameGrid(beta=1)
        for p in (-math.sqrt(g.c0),-2,float('nan'),1e100):
            with self.assertRaises(ValueError): g.canonical_scalar(p)
    def test_spatial_derivatives(self):
        g=FrameGrid(800,beta=.8); q=Profile(.03).field(g.r)[0]; j=g.jordan_geometry(q,q*0)
        np.testing.assert_allclose(np.gradient(j['radius'],g.h,edge_order=2),j['radius_r'],atol=8e-6)
        np.testing.assert_allclose(np.gradient(j['phi'],g.h,edge_order=2),j['phi_r'],atol=2e-6)
    def test_time_derivatives(self):
        g=FrameGrid(100,beta=.8); z=g.evolve(.03,.3); q,p=z['q'],z['p']; j=g.jordan_geometry(q,p); dq=g.rhs(q,p)[0]; h=1e-6
        np.testing.assert_allclose((g.jordan_scalar(q+h*dq)-g.jordan_scalar(q-h*dq))/(2*h),j['phi_t'],atol=5e-12)
        np.testing.assert_allclose(g.r*(np.exp(-g.beta*(q+h*dq))-np.exp(-g.beta*(q-h*dq)))/(2*h),j['radius_t'],atol=2e-10)
    def test_local_mass_not_adm(self):
        g=FrameGrid(200,beta=1); z=g.evolve_frames(.04,0); j=z['jordan']; self.assertLess(min(j['m_ms']),0); self.assertGreater(j['m_ms'][-1],0)
        self.assertAlmostEqual(j['m_ms'][-1],z['mass'][0],places=15)
    def test_symbolic_exact_nonminimal_solution(self):
        # Independent Jordan residual check, not a numerical frame round trip.
        # Einstein flat FLRW a=t^(1/3), chi=log(t)/sqrt(12*pi), V=0.
        import sympy as s
        from r12_nonminimal import verify_nonminimal
        t=s.Symbol('t',positive=True); x,y,z,p=s.symbols('x y z p',real=True)
        b=s.sqrt(12*s.pi)/8; c0=1-3*b*b/(4*s.pi)
        phi=s.sqrt(c0)*(t**s.Rational(1,8)-1)/b
        A=(1+b*p/s.sqrt(c0))**2
        metric=t**s.Rational(-1,4)*s.diag(-1,*([t**s.Rational(2,3)]*3))
        result=verify_nonminimal(metric,(t,x,y,z),s.zeros(4),phi,p,A)
        self.assertEqual(result['einstein_residual'],s.zeros(4)); self.assertEqual(result['scalar_residual'],0)

def initial_constraint_error(g, amplitude):
    """Independent numerical Jordan Hamiltonian residual on time-symmetric data.
    Uses the intrinsic curvature of d ell²=a_J² dr²+R² dOmega² directly.
    Only sampled away from the origin and outer boundary.
    """
    q=Profile(amplitude).field(g.r)[0]; j=g.jordan_geometry(q,q*0)
    a,R,A,phi=j['a'],j['radius'],j['A'],j['phi']; h=g.h
    D=lambda f: np.gradient(f,h,edge_order=2)
    mask=(g.r>.12)&(g.r<1.6); r=R[mask]
    Rp=D(R); App=D(A); ap=D(a)
    curv=2/r**2*(1-(Rp[mask]/a[mask])**2)-4/r*(D(Rp)[mask]/a[mask]**2-Rp[mask]*ap[mask]/a[mask]**3)
    lap=D(R**2*App/a)[mask]/(a[mask]*r*r)
    rho=.5*(D(phi)[mask]/a[mask])**2+g.jordan_potential(phi[mask])
    return float(np.max(abs(A[mask]*curv/2-8*np.pi*rho-lap)))

class ConstraintTests(unittest.TestCase):
    def test_jordan_initial_constraint_convergence(self):
        e=[initial_constraint_error(FrameGrid(n,beta=.8,mu=2,lam=10),.04) for n in (200,400,800)]
        self.assertGreater(e[0]/e[1],3); self.assertGreater(e[1]/e[2],3)
        self.assertLess(e[-1],.001)
