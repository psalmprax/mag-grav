"""Finite spherical Z2-breaking benchmark; NOT a magnetite material law.
Dimensionless r/R, field normalized by arbitrary scalar scale. Exterior linear
mass m>0; interior effective potential -k² f²/2 + f⁴/4. The phase/source
profile is prescribed: no energy cost, gravity backreaction or material mapping.
"""
import math
import unittest
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal, solve_banded


def critical(m):
    if not math.isfinite(m) or not 0 <= m <= 100:
        raise ValueError('exterior mass-radius outside [0,100]')
    if m == 0: return math.pi/2
    return brentq(lambda z:z*math.cos(z)+m*math.sin(z), math.pi/2, math.pi, xtol=1e-14)


def solve(k,m,n=200):
    """Positive stationary branch on uniform radial grid; discrete energy.
    Exact linear exterior eliminated by Robin boundary at r/R=1.
    Only m>0 supported for finite L2 norm of exterior field.
    """
    if not (math.isfinite(k) and 0<=k<=10 and math.isfinite(m) and .05<=m<=20 and isinstance(n,int) and 32<=n<=4000):
        raise ValueError('outside supported domain')
    h=1/n; r=np.arange(1,n+1)*h
    w=np.full(n,h); w[-1]/=2
    diag=np.full(n,2/h); diag[-1]=1/h+m
    off=np.full(n-1,-1/h)
    eigen, modes=eigh_tridiagonal(diag/w,off/np.sqrt(w[:-1]*w[1:]),select='i',select_range=(0,0))
    kd=math.sqrt(eigen[0]); kc=critical(m)
    # Near onset the grid can disagree with the continuum; fail closed.
    if (k>kc)!=(k>kd) or abs(k-kc)<1e-9:
        return {'status':'threshold_unresolved','critical':kc,'discrete_critical':kd}
    if k<=kc:
        return {'status':'stable_zero_branch','critical':kc,'discrete_critical':kd,'energy':0.,'surface':0.,'center_estimate':0.,'gradient_residual':0.,'minimum_radial_hessian_eigenvalue':float(eigen[0]-k*k)}
    d=diag-k*k*w; quart=w/r**2
    def linear(u):
        v=d*u; v[:-1]+=off*u[1:]; v[1:]+=off*u[:-1]; return v
    def energy(u):
        return .5*(np.sum(np.diff(np.r_[0.,u])**2)/h+m*u[-1]**2-k*k*np.dot(w,u*u))+.25*np.dot(quart,u**4)
    z=np.abs(modes[:,0])/np.sqrt(w)
    u=z*math.sqrt((k*k-eigen[0])/np.dot(quart,z**4))
    for i in range(100):
        grad=linear(u)+quart*u**3
        if np.max(np.abs(grad/w))<2e-8: break
        jac=d+3*quart*u*u
        band=np.zeros((3,n)); band[0,1:]=off; band[1]=jac; band[2,:-1]=off
        direction=solve_banded((1,1),band,-grad)
        if np.dot(direction,grad)>=0: direction=-grad/w
        e=energy(u); step=1.
        for _ in range(50):
            v=u+step*direction
            if np.min(v)>0 and energy(v)<=e+1e-4*step*np.dot(grad,direction)+1e-14: break
            step*=.5
        else: raise RuntimeError('line search failed')
        u=v
    else: raise RuntimeError('stationary solution not converged')
    residual=float(np.max(np.abs((linear(u)+quart*u**3)/w)))
    eig=float(eigh_tridiagonal((d+3*quart*u*u)/w,off/np.sqrt(w[:-1]*w[1:]),select='i',select_range=(0,0),eigvals_only=True)[0])
    if eig<=0 or energy(u)>=0 or np.max(u/r)>k*(1+1e-6): raise RuntimeError('branch acceptance failed')
    # surface derivative from exact exterior f=f(1)e^-m(r-1)/r
    return {'status':'nonzero_radial_stationary_branch','critical':kc,'discrete_critical':kd,'energy':float(energy(u)*4*math.pi),'surface':float(u[-1]),'center_estimate':float(u[0]/h),'gradient_residual':residual,'minimum_radial_hessian_eigenvalue':eig,'exterior_surface_derivative':float(-(1+m)*u[-1]),'stationary_energy_identity_residual':float(abs(energy(u)+.25*np.dot(quart,u**4))*4*math.pi),'iterations':i}


def activation_threshold(m,k0_squared,k1_squared):
    """Prescribed phase fraction p in [0,1], k² interpolation. No calibration."""
    if not all(math.isfinite(x) for x in (k0_squared,k1_squared)) or not 0<=k0_squared<k1_squared<=100: raise ValueError('invalid phase range')
    return (critical(m)**2-k0_squared)/(k1_squared-k0_squared)

class ThresholdTests(unittest.TestCase):
    def test_massless(self): self.assertEqual(critical(0),math.pi/2)
    def test_match(self):
        for m in (.05,1,20,100):
            k=critical(m); self.assertAlmostEqual(k*math.cos(k)+m*math.sin(k),0,places=11)
    def test_monotonic(self): self.assertTrue(critical(.1)<critical(1)<critical(10)<math.pi)
    def test_invalid(self):
        for x in (-1,float('nan'),101):
            with self.assertRaises(ValueError): critical(x)
    def test_zero(self): self.assertEqual(solve(1,1)['status'],'stable_zero_branch')
    def test_marginal(self): self.assertEqual(solve(critical(1),1)['status'],'threshold_unresolved')
    def test_nonzero(self):
        a=solve(3,1); self.assertGreater(a['surface'],0); self.assertLess(a['energy'],0); self.assertGreater(a['minimum_radial_hessian_eigenvalue'],0)
    def test_residual(self): self.assertLess(solve(3,1)['gradient_residual'],2e-8)
    def test_exterior(self):
        a=solve(3,1); self.assertAlmostEqual(a['exterior_surface_derivative'],-2*a['surface'])
    def test_grid_convergence(self):
        a,b,c=[solve(3,1,n)['surface'] for n in (64,128,256)]
        self.assertGreater(abs(a-b)/abs(b-c),3.7)
    def test_discrete_threshold(self):
        a,b=[solve(1,1,n) for n in (64,128)]
        self.assertGreater(abs(a['discrete_critical']-a['critical'])/abs(b['discrete_critical']-b['critical']),3.9)
    def test_phase(self):
        p=activation_threshold(1,1,9); self.assertTrue(0<p<1); self.assertAlmostEqual(1+8*p,critical(1)**2)
    def test_inputs(self):
        for args in ((3,0),(11,1),(3,1,12),(float('nan'),1)):
            with self.assertRaises(ValueError): solve(*args)
    def test_maximum(self): self.assertLess(solve(3,1)['center_estimate'],3)

def independent_bvp(k,m):
    """Independent collocation in f rather than u; benchmark only."""
    from scipy.integrate import solve_bvp
    if not (2.5<=k<=4 and .5<=m<=2 and k>critical(m)+.1): raise ValueError('BVP benchmark domain')
    r=np.linspace(0,1,120)
    z=critical(m); f=np.sinc(z*r/np.pi)*math.sqrt(k*k-z*z)
    res=solve_bvp(lambda r,y:np.vstack((y[1],-k*k*y[0]+y[0]**3)),
        lambda a,b:np.array([a[1],b[1]+(1+m)*b[0]]),r,np.vstack((f,np.gradient(f,r))),
        S=np.array([[0.,0.],[0.,-2.]]),tol=1e-10,max_nodes=10000)
    if not res.success or np.min(res.y[0])<=0: raise RuntimeError('independent collocation failed')
    return float(res.y[0,0]),float(res.y[0,-1])

class IndependentTests(unittest.TestCase):
    def test_collocation(self):
        c,s=independent_bvp(3,1)
        a=solve(3,1,400)
        self.assertAlmostEqual(a['surface'],s,places=4)
        self.assertAlmostEqual(a['center_estimate'],c,places=4)
    def test_branch_energy_identity(self):
        # On the stationary solution E is negative: gradient balance means E=-int f^4/4.
        self.assertLess(solve(3,1)['stationary_energy_identity_residual'],1e-8)
