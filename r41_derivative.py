"""Restricted disformal geometry and linear coupled-field response, c=1.
No dynamical metric, material calibration, or novel-force claim.
"""
import math
import unittest
import numpy as np
import sympy as sp
from scipy.linalg import eigh
from scipy.integrate import solve_ivp

ETA=np.diag([-1.,1.,1.,1.])

def disformal(C,D,p):
    """Constant coefficients and covector on Minkowski background; pointwise only."""
    p=np.asarray(p,float)
    if p.shape!=(4,) or not np.isfinite(p).all() or not all(map(math.isfinite,(C,D))) or C<=0:
        raise ValueError('invalid metric parameters')
    X=float(p@ETA@p); gap=1+D*X/C
    g=C*ETA+D*np.outer(p,p)
    if not np.isfinite(g).all() or not math.isfinite(gap) or gap<=1e-10 or np.linalg.cond(g)>1e10:
        raise ValueError('degenerate, non-Lorentzian, or ill-conditioned metric')
    u=ETA@p
    inv=(ETA-(D/C)/gap*np.outer(u,u))/C
    eig=np.linalg.eigvalsh(g)
    if not (eig[0]<0 and np.all(eig[1:]>0)):
        raise ValueError('signature not verified')
    # D>=0 implies every matter-null vector is background causal. Negative D
    # is not rejected as a theory, but it does not pass this cone policy.
    return dict(metric=g,inverse=inv,det_ratio=C**4*gap,gap=gap,
                nested_cone=bool(D>=0 or not np.any(p)),constant_metric_curvature=0.)

def derivative_medium(d,rho,pressure):
    """Frozen diagonal stress background, L=-1/2(eta^ab-d T^ab)phi_a phi_b.
    This is a quadratic scalar principal-symbol test, not coupled matter dynamics.
    """
    p=np.asarray(pressure,float)
    if p.shape!=(3,) or not np.isfinite(p).all() or not all(map(math.isfinite,(d,rho))) or rho<0:
        raise ValueError('invalid medium')
    K=1+d*rho; G=1-d*p
    if not math.isfinite(K) or not np.isfinite(G).all() or K<=0 or np.any(G<=0):
        raise ValueError('ghost or nonpositive gradient coefficient')
    speeds=G/K
    if not np.isfinite(speeds).all(): raise ValueError('overflow')
    return dict(kinetic=K,gradient=G,speed_squared=speeds,background_subluminal=bool(np.all(speeds<=1+1e-13)))

def modes(H,M,a,b):
    """H positive kinetic metric, M positive-semidefinite mass-squared matrix.
    Source and probe are covectors. Columns of V are H-orthonormal.
    """
    H,M,a,b=map(lambda x:np.asarray(x,float),(H,M,a,b))
    n=a.size
    if a.ndim!=1 or not 1<=n<=16 or b.shape!=(n,) or H.shape!=(n,n) or M.shape!=(n,n): raise ValueError('shape')
    if not all(np.isfinite(v).all() for v in (H,M,a,b)) or not np.array_equal(H,H.T) or not np.array_equal(M,M.T): raise ValueError('finite symmetric matrices required')
    if np.linalg.eigvalsh(H)[0]<=0 or np.linalg.cond(H)>1e10: raise ValueError('kinetic metric')
    # Reject negative computed eigenvalues rather than silently clipping tachyons.
    w,V=eigh(M,H)
    if not np.isfinite(w).all() or np.any(w<0): raise ValueError('negative mass squared or overflow')
    return w,V,V.T@a,V.T@b

def static_response(H,M,a,b,k):
    if not math.isfinite(k) or k<0: raise ValueError('wave number')
    w,V,A,B=modes(H,M,a,b); den=w+k*k
    if np.any(den<=0) or not np.isfinite(den).all(): raise ValueError('singular or overflowing static operator')
    cross=float(np.sum(A*B/den)); aa=float(np.sum(A*A/den)); bb=float(np.sum(B*B/den))
    direct=float(np.asarray(a)@np.linalg.solve(np.asarray(M)+k*k*np.asarray(H),b))
    return dict(cross=cross,direct=direct,cauchy_bound=math.sqrt(aa*bb),mode_weights=(A*B).tolist())

def radial_response(H,M,a,b,r):
    """Static point-source Green kernel at r>0, normalized units."""
    if not math.isfinite(r) or r<=0: raise ValueError('radius')
    w,V,A,B=modes(H,M,a,b)
    return float(np.sum(A*B*np.exp(-np.sqrt(w)*r))/(4*math.pi*r))

def forced(H,M,a,b,k,omega,t):
    """Initially resting modes driven by b*cos(omega*t); finite duration, no damping.
    Stable exact resonance limit via product-of-sinc expression.
    """
    if not all(math.isfinite(x) and x>=0 for x in (k,omega,t)): raise ValueError('invalid drive')
    w,V,A,B=modes(H,M,a,b); f=np.sqrt(w+k*k)
    if not np.isfinite(f).all() or max(float(np.max(f)),omega)*t>1e6: raise ValueError('unsupported phase')
    plus=(f+omega)*t/2; minus=(f-omega)*t/2
    q=B*t*t/2*np.sinc(plus/np.pi)*np.sinc(minus/np.pi)
    # velocity = B*(f sin(ft)-omega sin(omega*t))/(f^2-omega^2)
    # stable divided difference using sum/difference trig identities.
    v=B*t/2*(np.cos(plus)*np.sinc(minus/np.pi)+np.cos(minus)*np.sinc(plus/np.pi))
    E=float(.5*np.sum(v*v+f*f*q*q))
    probe=float(A@q)
    bound=math.sqrt(2*E*float(np.sum(A*A/(f*f)))) if np.all(f>0) else None
    if not all(math.isfinite(x) for x in (probe,E)) or (bound is not None and not math.isfinite(bound)):
        raise ValueError('overflow in driven response')
    return dict(probe=probe,energy=E,energy_amplitude_bound=bound,coordinates=(V@q).tolist(),velocity=(V@v).tolist())

def independent_drive(H,M,b,k,omega,t):
    H=np.asarray(H,float); L=np.asarray(M,float)+k*k*H; b=np.asarray(b,float); n=len(b)
    if t==0: return np.zeros(2*n+1)
    def rhs(s,y):
        v=y[n:2*n]; force=b*math.cos(omega*s)
        return np.r_[v,np.linalg.solve(H,force-L@y[:n]),force@v]
    sol=solve_ivp(rhs,(0,t),np.zeros(2*n+1),method='DOP853',rtol=2e-12,atol=2e-13)
    if not sol.success: raise RuntimeError(sol.message)
    return sol.y[:,-1]

def symbolic_checks():
    C,D,X=sp.symbols('C D X', real=True, nonzero=True)
    # Rank-one inverse coefficient cancels in product.
    return {'rank_one_inverse':sp.factor(D/C-D/(C+D*X)-D**2*X/(C*(C+D*X)))}

def benchmark():
    H=np.eye(2); M=np.diag([1.,9.]); a=[1.,1.]; b=[1.,-1.]
    rows=[dict(k=k,**static_response(H,M,a,b,k)) for k in [0,.5,1,2,5,10,100]]
    radial=[dict(r=r,response=radial_response(H,M,a,b,r)) for r in [.01,.1,1,2,5]]
    drive=[]
    for t in [1.,5.,10.,20.,40.]:
        q=forced(H,M,a,b,0,1,t); ref=independent_drive(H,M,b,0,1,t)
        drive.append(dict(t=t,**q,work=float(ref[-1]),energy_work_error=abs(q['energy']-ref[-1]),state_error=float(np.max(np.abs(np.r_[q['coordinates'],q['velocity']]-ref[:-1])))))
    metric=[]
    for d in [-.5,0,.5,.9,.99,1.,1.1]:
        try:
            q=disformal(1,d,[1,0,0,0]); metric.append(dict(D=d,gap=q['gap'],nested=q['nested_cone'],matter_speed=math.sqrt(q['gap'])))
        except ValueError as e: metric.append(dict(D=d,rejected=str(e)))
    med=[]
    for d in [-.5,0,.5,1,1.9,2]:
        try:
            q=derivative_medium(d,1,[.5,0,-.25]); med.append(dict(D=d,speed_squared=q['speed_squared'].tolist(),subluminal=q['background_subluminal']))
        except ValueError as e: med.append(dict(D=d,rejected=str(e)))
    return dict(scope='constant-background geometry and linear prescribed-source models; normalized units',static=rows,radial=radial,driven=drive,metrics=metric,medium=med,symbolic={k:str(v) for k,v in symbolic_checks().items()})

class TestDerivative(unittest.TestCase):
    def test_inverse(self):
        for p in ([1,0,0,0],[0,2,0,0],[1,1,0,0],[.5,.4,.3,.2]):
            q=disformal(2,.3,p); np.testing.assert_allclose(q['metric']@q['inverse'],np.eye(4),atol=1e-13); self.assertAlmostEqual(-np.linalg.det(q['metric']),q['det_ratio'])
    def test_signature(self):
        for d in (1,2):
            with self.assertRaises(ValueError): disformal(1,d,[1,0,0,0])
    def test_cones(self):
        self.assertTrue(disformal(1,.5,[1,0,0,0])['nested_cone']); self.assertFalse(disformal(1,-.5,[1,0,0,0])['nested_cone'])
    def test_null_gradient(self): self.assertAlmostEqual(disformal(1,.5,[1,1,0,0])['det_ratio'],1)
    def test_symbolic(self): self.assertEqual(symbolic_checks()['rank_one_inverse'],0)
    def test_medium(self): np.testing.assert_allclose(derivative_medium(.5,1,[.5,0,-.25])['speed_squared'],[.5,2/3,.75])
    def test_medium_superluminal(self): self.assertFalse(derivative_medium(-.5,1,[.5,0,-.25])['background_subluminal'])
    def test_medium_invalid(self):
        for d in (-1,2):
            with self.assertRaises(ValueError): derivative_medium(d,1,[.5,0,-.25])
    def test_static(self):
        q=static_response(np.eye(2),np.diag([1.,9.]),[1,1],[1,-1],0); self.assertAlmostEqual(q['cross'],8/9); self.assertAlmostEqual(q['cross'],q['direct']); self.assertLessEqual(abs(q['cross']),q['cauchy_bound'])
    def test_static_mixed(self):
        H=np.array([[2.,.4],[.4,1.]]); M=np.array([[3.,.5],[.5,1.]]); q=static_response(H,M,[1,3],[2,-1],.7); self.assertAlmostEqual(q['cross'],q['direct'])
    def test_basis(self):
        H=np.eye(2); M=np.diag([1.,9.]); a=np.array([1.,1.]); b=np.array([1.,-1.]); S=np.array([[2.,.3],[.4,1.]])
        self.assertAlmostEqual(static_response(H,M,a,b,.5)['cross'],static_response(S.T@H@S,S.T@M@S,S.T@a,S.T@b,.5)['cross'])
    def test_degenerate_cancellation(self): self.assertEqual(static_response(np.eye(2),np.eye(2),[1,1],[1,-1],1)['cross'],0)
    def test_radial(self): self.assertAlmostEqual(radial_response(np.eye(2),np.diag([1.,9.]),[1,1],[1,-1],1),(math.exp(-1)-math.exp(-3))/(4*math.pi))
    def test_invalid_modes(self):
        for H,M in [(np.diag([1.,-1.]),np.eye(2)),(np.eye(2),np.diag([1.,-1.]))]:
            with self.assertRaises(ValueError): modes(H,M,[1,1],[1,1])
    def test_massless_zero(self):
        with self.assertRaises(ValueError): static_response([[1]],[[0]],[1],[1],0)
        self.assertAlmostEqual(forced([[1]],[[0]],[1],[1],0,0,2)['probe'],2)
    def test_resonance(self):
        t=3.; q=forced([[1]],[[1]],[1],[1],0,1,t); self.assertAlmostEqual(q['probe'],t*math.sin(t)/2); self.assertAlmostEqual(q['velocity'][0],(math.sin(t)+t*math.cos(t))/2)
    def test_near_resonance(self): self.assertAlmostEqual(forced([[1]],[[1]],[1],[1],0,1+1e-12,3)['probe'],forced([[1]],[[1]],[1],[1],0,1,3)['probe'],places=10)
    def test_energy_work(self):
        H=np.array([[2.,.4],[.4,1.]]); M=np.array([[3.,.5],[.5,1.]]); b=[2,-1]; a=[1,3]
        for t in [1.,8.]:
            q=forced(H,M,a,b,.7,1,t); ref=independent_drive(H,M,b,.7,1,t); np.testing.assert_allclose(np.r_[q['coordinates'],q['velocity']],ref[:-1],atol=1e-10); self.assertAlmostEqual(q['energy'],ref[-1],places=9)
    def test_driven_energy_bound(self):
        for t in (0,1,5,20,40):
            q=forced(np.eye(2),np.diag([1.,9.]),[1,1],[1,-1],0,1,t)
            self.assertLessEqual(abs(q['probe']),q['energy_amplitude_bound']+1e-12)
    def test_massless_bound_unavailable(self): self.assertIsNone(forced([[1]],[[0]],[1],[1],0,0,1)['energy_amplitude_bound'])
    def test_zero_time(self): self.assertEqual(forced([[1]],[[1]],[1],[1],0,1,0)['energy'],0)
    def test_invalid_metric(self):
        for C,D,p in [(0,1,[1,0,0,0]),(1,float('nan'),[1,0,0,0]),(1,1,[1,0])]:
            with self.assertRaises(ValueError): disformal(C,D,p)

if __name__=='__main__': unittest.main()
