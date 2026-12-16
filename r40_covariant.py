"""Finite conserved stationary mass-current benchmark and local multifield screen.
SI source integrals; scalar screen in reduced Planck units. Not a constitutive
model, plasma device, or nonlinear Einstein solution.
"""
import math
import unittest
import numpy as np
import sympy as sp
from scipy.integrate import quad
from r38_rotation import G, C


def _check_source(ri,ro,h,rho,beta,s):
    if not all(math.isfinite(x) for x in (ri,ro,h,rho,beta,s)) or not (0<ri<ro and h>0 and rho>0 and abs(beta)<1 and s>=1):
        raise ValueError('finite positive annular geometry and density, subluminal flow, support factor >=1 required')
    # Conservative weak-field bound: enclose source by integrating over a ball
    # of diameter D around each source point, density <= rho*(1+s*beta^2).
    D=2*math.hypot(ro,h)
    bound=2*math.pi*G*rho*(1+s*beta**2)*D**2/C**2
    if not math.isfinite(bound) or bound>1e-4:
        raise ValueError('weak-field domain exceeded')
    return bound


def local_tensors(phi,rho,beta,s=1.):
    """Orthonormal Cartesian contravariant T/c^2, mass-density units.
    rho is LAB dust energy density / c^2, not proper rest density.
    Static support energy density is s*rho*beta^2; its hoop tension cancels dust stress.
    """
    if not all(math.isfinite(x) for x in (phi,rho,beta,s)) or not(rho>0 and abs(beta)<1 and s>=1):
        raise ValueError('invalid local parameters')
    if not math.isfinite(rho*(1+s*beta**2)): raise ValueError('overflow')
    t=np.array([-math.sin(phi),math.cos(phi),0.]); w=np.r_[1.,beta*t]
    dust=rho*np.outer(w,w)
    support=np.zeros((4,4)); support[0,0]=s*rho*beta**2
    support[1:,1:]=-dust[1:,1:]
    return dust,support,dust+support


def source_ledger(ri,ro,h,rho,beta,s=1.):
    bound=_check_source(ri,ro,h,rho,beta,s)
    volume=2*h*math.pi*(ro-ri)*(ro+ri)
    moving=rho*volume; support=s*beta**2*moving
    mean_r=(2/3)*(ro**2+ro*ri+ri**2)/(ro+ri)
    return dict(volume_m3=volume,dust_energy_J=moving*C**2,
                support_energy_J=support*C**2,total_mass_equivalent_kg=moving+support,
                dust_proper_rest_mass_kg=moving*math.sqrt(1-beta**2),
                angular_momentum_kg_m2_s=moving*beta*C*mean_r,
                total_linear_momentum=[0.,0.,0.],integrated_spatial_stress=np.zeros((3,3)).tolist(),
                weak_potential_bound=bound)


def axis_fields(ri,ro,h,rho,beta,z,s=1.):
    """Stationary linearized GR axis: precession and slow-probe gravitoelectric acceleration.
    Nested adaptive quadrature, with analytic rationalization of the axial acceleration.
    """
    _check_source(ri,ro,h,rho,beta,s)
    if not math.isfinite(z) or abs(z)>1e5*max(ro,h): raise ValueError('unsupported axis position')
    # Integral dz' (r^2+(z-z')^2)^(-3/2). Quadrature avoids subtracting near equal values far away.
    def axial(r):
        return quad(lambda u: (r*r+(z-u)**2)**(-1.5),-h,h,epsabs=0,epsrel=2e-11)[0]
    drag=4*math.pi*G*rho*beta/C*quad(lambda r:r*r*axial(r),ri,ro,epsabs=0,epsrel=2e-11)[0]
    # Stable rationalized axial acceleration; T_ii total = 0.
    def grav(r):
        a=math.hypot(r,z-h); b=math.hypot(r,z+h)
        return r*(4*z*h)/(a*b*(a+b))
    gz=-2*math.pi*G*rho*(1+s*beta**2)*quad(grav,ri,ro,epsabs=1e-25,epsrel=2e-11)[0]
    return drag,gz


def axis_independent(ri,ro,h,rho,beta,z,s=1.,n=48):
    """Independent tensor-product Gauss-Legendre integration of the source kernel."""
    _check_source(ri,ro,h,rho,beta,s)
    if not isinstance(n,int) or not 4<=n<=256 or not math.isfinite(z): raise ValueError('invalid quadrature')
    x,w=np.polynomial.legendre.leggauss(n)
    r=((ro+ri)/2+(ro-ri)/2*x)[:,None]; u=(h*x)[None,:]
    W=w[:,None]*w[None,:]*(ro-ri)/2*h
    denom=(r*r+(z-u)**2)**1.5
    return (float(4*math.pi*G*rho*beta/C*np.sum(W*r*r/denom)),
            float(-2*math.pi*G*rho*(1+s*beta**2)*np.sum(W*r*(z-u)/denom)))


def local_coupling(K,a,b,F=1.):
    """Metric scalar-tensor theory at one background, reduced Planck units.
    K Jordan kinetic metric; a=grad ln F, b=grad ln f_EM.
    Einstein H=K/F+3/2 aa^T; alpha=-a/2. Local only, no potential/stability certificate.
    """
    K=np.asarray(K,dtype=float); a=np.asarray(a,dtype=float); b=np.asarray(b,dtype=float)
    if a.ndim!=1 or not 1<=a.size<=16 or b.shape!=a.shape or K.shape!=(a.size,a.size) or not math.isfinite(F) or F<=0:
        raise ValueError('invalid dimensions or F')
    if not all(np.isfinite(v).all() for v in (K,a,b)) or not np.array_equal(K,K.T): raise ValueError('finite symmetric K required')
    base=K/F
    try: L=np.linalg.cholesky(base)
    except np.linalg.LinAlgError as e: raise ValueError('positive Jordan kinetic matrix required') from e
    if not np.isfinite(base).all() or np.linalg.cond(base)>1e10: raise ValueError('unsupported conditioning')
    x=np.linalg.solve(L,a); y=np.linalg.solve(L,b)
    u=float(x@x); v=float(x@y); w=float(y@y)
    if not all(math.isfinite(t) for t in (u,v,w)) or max(u,w)>1e8: raise ValueError('unsupported normalized gradients')
    denom=1+1.5*u
    # Parallel / orthogonal decomposition avoids subtracting large similar numbers.
    if u:
        proj=v/u; orth=y-proj*x
        em=float(orth@orth)+proj**2*u/denom
    else: em=w
    return dict(matter_norm2=u/(4*denom),cross=-v/(2*denom),em_norm2=em,
                matter_bound=1/6,kinetic_metric=base+1.5*np.outer(a,a))


def symbolic_checks():
    x,y,r,e,b,s=sp.symbols('x y r e b s',real=True)
    rr=sp.sqrt(x*x+y*y); j=e*b*sp.Matrix([-y/rr,x/rr,0])
    # e may depend on cylindrical radius and z; include arbitrary radial derivative.
    q=sp.Function('q')(rr); j=q*j
    T=e*b*b*sp.Matrix([-y/rr,x/rr,0])*sp.Matrix([-y/rr,x/rr,0]).T
    div=lambda A:sp.Matrix([sum(sp.diff(A[i,k],c) for k,c in enumerate((x,y,sp.Symbol('z')))) for i in range(3)])
    u=sp.symbols('u',positive=True)
    return {'current_divergence':sp.simplify(sp.diff(j[0],x)+sp.diff(j[1],y)),
            'stress_divergence_x':sp.simplify(div(T-T)[0]),
            'stress_divergence_y':sp.simplify(div(T-T)[1]),
            'stress_divergence_z':sp.simplify(div(T-T)[2]),
            'dust_radial_force_x':sp.simplify(div(T)[0]+e*b*b*x/(x*x+y*y)),
            'dust_radial_force_y':sp.simplify(div(T)[1]+e*b*b*y/(x*x+y*y)),
            'matter_bound_gap_identity':sp.simplify(sp.Rational(1,6)-u/(4+6*u)-1/(6+9*u))}


def benchmark():
    # Arbitrary low-speed mathematical source, not a physical apparatus design.
    args=(.8,1.2,.2,100.,1e-6)
    ledger=source_ledger(*args)
    fields=[]
    for z in [0.,.5,1.,2.,10.]:
        p,g=axis_fields(*args,z); q,k=axis_independent(*args,z)
        fields.append(dict(z=z,precession_rad_s=p,acceleration_m_s2=g,independent_precession=q,independent_acceleration=k))
    rows=[]
    for a in [.01,.1,1.,10.,100.,1000.]:
        out=local_coupling(np.eye(2),[a,0],[a,1])
        rows.append(dict(gradient=a,**{k:v for k,v in out.items() if k!='kinetic_metric'}))
    return dict(scope='prescribed stationary flat-background stress-energy, linearized GR; local metric scalar-tensor screening only',ledger=ledger,axis=fields,coupling=rows,
                symbolic={k:str(v) for k,v in symbolic_checks().items()})


class TestCovariant(unittest.TestCase):
    def test_symbolic(self): self.assertTrue(all(v==0 for v in symbolic_checks().values()))
    def test_stress(self):
        d,s,t=local_tensors(.7,3,.4); np.testing.assert_array_equal(t[1:,1:],np.zeros((3,3)))
        self.assertAlmostEqual(s[0,0],3*.4**2)
    def test_dec(self):
        for b in [0,.5,.99,-.9]:
            d,s,t=local_tensors(.2,2,b,1.5)
            # Dust and static support individually satisfy DEC (rho_s >= |p_s|).
            self.assertGreaterEqual(s[0,0]+1e-14,np.linalg.norm(s[1:,1:],2))
            self.assertGreaterEqual(t[0,0]+1e-14,2*np.linalg.norm(t[0,1:]))
    def test_invalid_source(self):
        for args in [(0,1,1,1,.1),(1,1,1,1,.1),(1,2,1,1,1),(1,2,1,1,.1,.9),(1,2,1,1e30,.1)]:
            with self.assertRaises(ValueError): source_ledger(*args)
    def test_ledger(self):
        q=source_ledger(1,2,.5,2,.1)
        self.assertAlmostEqual(q['total_mass_equivalent_kg'],6*math.pi*1.01)
        self.assertEqual(q['total_linear_momentum'],[0.,0.,0.])
    def test_independent(self):
        for z in [0,.5,1,2,10]:
            p,g=axis_fields(.8,1.2,.2,100,1e-6,z); q,k=axis_independent(.8,1.2,.2,100,1e-6,z)
            self.assertAlmostEqual(p/q,1,places=11)
            if z: self.assertAlmostEqual(g/k,1,places=11)
            else: self.assertLess(abs(k),1e-22)
    def test_parity(self):
        p,g=axis_fields(1,2,.2,1,.1,1); q,k=axis_fields(1,2,.2,1,-.1,-1)
        self.assertEqual(p,-q); self.assertEqual(g,-k)
    def test_nonrotating(self): self.assertEqual(axis_fields(1,2,.2,1,0,1)[0],0)
    def test_far_field(self):
        args=(1,2,.2,1,1e-5); ledger=source_ledger(*args); z=1e4
        p,g=axis_fields(*args,z)
        self.assertAlmostEqual(p/(2*G*ledger['angular_momentum_kg_m2_s']/C**2/z**3),1,places=6)
        self.assertAlmostEqual(g/(-G*ledger['total_mass_equivalent_kg']/z**2),1,places=6)
    def test_bound(self):
        for a in [.01,1,1000]:
            self.assertLess(local_coupling(np.eye(2),[a,a],[1,0])['matter_norm2'],1/6)
    def test_orthogonality(self): self.assertEqual(local_coupling(np.eye(2),[2,0],[0,9])['cross'],0)
    def test_parallel(self):
        q=local_coupling(np.eye(2),[100,0],[200,0]); self.assertLess(abs(q['cross']),2/3)
    def test_direct(self):
        K=np.array([[2.,.4],[.4,1.]]); a=np.array([.5,1]); b=np.array([2.,-.3]); q=local_coupling(K,a,b,2.)
        H=q['kinetic_metric']; self.assertAlmostEqual(q['cross'],-a@np.linalg.solve(H,b)/2)
        self.assertAlmostEqual(q['em_norm2'],b@np.linalg.solve(H,b))
        self.assertAlmostEqual(q['matter_norm2'],a@np.linalg.solve(H,a)/4)
    def test_basis(self):
        K=np.eye(2); a=np.array([1.,2]); b=np.array([3.,-4]); S=np.array([[1.,2],[.4,1.]])
        q=local_coupling(K,a,b); v=local_coupling(S.T@K@S,S.T@a,S.T@b)
        for k in ('cross','matter_norm2','em_norm2'): self.assertAlmostEqual(q[k],v[k],places=11)
    def test_invalid_kinetic(self):
        for K,F in [(np.diag([1.,-1]),1),(np.eye(2),0),(np.array([[1,2],[0,1]]),1),(np.diag([1.,1e-12]),1)]:
            with self.assertRaises(ValueError): local_coupling(K,[1,1],[1,1],F)
    def test_zero_gradient(self):
        q=local_coupling(np.eye(2),[0,0],[2,3]); self.assertEqual(q['matter_norm2'],0); self.assertEqual(q['em_norm2'],13)
    def test_cauchy(self):
        q=local_coupling(np.eye(2),[3,4],[5,6]); self.assertLessEqual(q['cross']**2,q['matter_norm2']*q['em_norm2']+1e-14)
