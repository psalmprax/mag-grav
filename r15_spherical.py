"""Massless Einstein-scalar evolution in polar-areal spherical symmetry, G=c=1.
Method of lines, second order space, RK4 time. Restricted to regular weak fields
and short times before the outer boundary can interact with compact initial data.
Not an Einstein-Maxwell-material or a warp solver. No rigorous error enclosure.
"""
from dataclasses import dataclass
import math
import unittest
import numpy as np
from r14_initial_data import Profile

@dataclass(frozen=True)
class Grid:
    n: int=200
    radius: float=4.
    def __post_init__(self):
        if type(self.n) is not int or not 40<=self.n<=20000 or not math.isfinite(self.radius) or not 2<=self.radius<=20 or self.radius/self.n>.1:
            raise ValueError('require 40..20000 cells, radius 2..20, spacing <=0.1')
    @property
    def h(self): return self.radius/self.n
    @property
    def r(self): return np.linspace(0,self.radius,self.n+1)
    def fields(self,q,p):
        q,p=np.asarray(q,float),np.asarray(p,float)
        if q.shape!=(self.n+1,) or p.shape!=q.shape or not np.all(np.isfinite(q)) or not np.all(np.isfinite(p)) or max(np.max(abs(q)),np.max(abs(p)))>10:
            raise ValueError('invalid field arrays')
        d=np.gradient(q,self.h,edge_order=2); d[0]=0.
        return q,p,d
    def geometry(self,q,p):
        q,p,d=self.fields(q,p); r=self.r; h=self.h
        # Midpoint piecewise-constant integrating-factor update, exact for each
        # frozen source. Use derivative at face, not average of nodal derivatives.
        rf=(r[1:]+r[:-1])/2
        wf=(np.diff(q)/h)**2+((p[1:]+p[:-1])/2)**2
        k=4*np.pi*rf*wf; z=k*h
        # Integrate linear mass equation with vectorized integrating factor.
        # Avoid overflow by bounding the accumulated exponent; fail closed.
        J=np.r_[0.,np.cumsum(z)]
        if J[-1]>20: raise ValueError('outside supported weak-field integration range')
        increments=rf/2*(-np.expm1(-z))*np.exp(J[1:])
        m=np.r_[0.,np.cumsum(increments)]*np.exp(-J)
        C=np.divide(2*m,r,out=np.zeros_like(r),where=r>0)
        if np.max(C)>=.2 or not np.all(np.isfinite(C)): raise ValueError('outside supported compactness range (<0.2)')
        # log(alpha/a)' = (a²-1)/r, normalized to Schwarzschild time at R.
        # Equivalent constraint: d log(v/(1-C))/dr = 4 pi r W.
        # Reuse the integrating factor; exterior vacuum is exactly normalized.
        v=(1-C)*np.exp(J-J[-1])
        a=1/np.sqrt(1-C); alpha=v*a
        return dict(m=m,C=C,v=v,a=a,alpha=alpha,phi_r=d)
    def rhs(self,q,p):
        geom=self.geometry(q,p); v=geom['v']; r=self.r; h=self.h
        dq=v*p
        vf=(v[1:]+v[:-1])/2; rf=(r[1:]+r[:-1])/2
        flux=rf**2*vf*np.diff(q)/h
        dp=np.zeros_like(p)
        # Exact spherical shell volumes, including the half cell at the center.
        dp[1:-1]=3*np.diff(flux)/(rf[1:]**3-rf[:-1]**3)
        dp[0]=6*vf[0]*(q[1]-q[0])/h**2
        dq[-1]=0.; dp[-1]=0.
        return dq,dp
    def evolve(self,amplitude=.03,t_end=.7,cfl=.2):
        if not math.isfinite(amplitude) or abs(amplitude)>.07 or not math.isfinite(t_end) or not 0<=t_end<=self.radius-1-5*self.h or not .01<=cfl<=.3:
            raise ValueError('outside supported amplitude, time or CFL range')
        profile=Profile(amplitude); profile.require_regular()
        q=profile.field(self.r)[0]; p=np.zeros_like(q)
        steps=max(1,math.ceil(t_end/(cfl*self.h))); dt=t_end/steps
        if steps>100000: raise ValueError('step budget exceeded')
        times=[0.]; masses=[]; peaks=[]; centers=[]; flux_integral=0.
        idx=int(round(1/self.h)); flux_prev=0.; local_initial=None
        def observe(t):
            nonlocal flux_integral,flux_prev,local_initial
            g=self.geometry(q,p); m=g['m']; C=g['C']; v=g['v']
            f=4*np.pi*self.r[idx]**2*v[idx]*(1-C[idx])*p[idx]*g['phi_r'][idx]
            if local_initial is None: local_initial=float(m[idx])
            else: flux_integral+=dt*(flux_prev+f)/2
            flux_prev=f; masses.append(float(m[-1])); peaks.append(float(max(C))); centers.append(float(q[0]))
            return g
        geom=observe(0.)
        initial_mass=masses[0]
        for i in range(steps if t_end else 0):
            k1,l1=self.rhs(q,p); k2,l2=self.rhs(q+dt*k1/2,p+dt*l1/2)
            k3,l3=self.rhs(q+dt*k2/2,p+dt*l2/2); k4,l4=self.rhs(q+dt*k3,p+dt*l3)
            q=q+dt*(k1+2*k2+2*k3+k4)/6; p=p+dt*(l1+2*l2+2*l3+l4)/6
            times.append((i+1)*dt); geom=observe(times[-1])
            # Monitor the last five cells for leakage or boundary contamination.
            if max(np.max(abs(q[-5:])),np.max(abs(p[-5:])))>1e-8: raise RuntimeError('outer boundary buffer contaminated')
        return dict(r=self.r,q=q,p=p,geometry=geom,time=np.array(times),mass=np.array(masses),peak_compactness=np.array(peaks),center=np.array(centers),steps=steps if t_end else 0,dt=dt,initial_mass=initial_mass,flux_radius=float(self.r[idx]),flux_residual=float(geom['m'][idx]-local_initial-flux_integral))

class Tests(unittest.TestCase):
    def test_vacuum(self):
        z=Grid(80).evolve(0,.3); np.testing.assert_array_equal(z['mass'],0); np.testing.assert_array_equal(z['geometry']['v'],1)
    def test_initial_constraint(self):
        g=Grid(400); p=Profile(.04); q=p.field(g.r)[0]; z=g.geometry(q,np.zeros_like(q)); ref=p.solve(g.r); np.testing.assert_allclose(z['m'],ref['M'],atol=2e-6)
    def test_exterior(self):
        g=Grid(); q=Profile(.03).field(g.r)[0]; z=g.geometry(q,np.zeros_like(q)); mask=g.r>=1.1; np.testing.assert_allclose(z['m'][mask],z['m'][-1],atol=1e-15); np.testing.assert_allclose(z['alpha'][mask]**2,1-z['C'][mask],atol=2e-7)
    def test_weak_field(self):
        from r14_radial_wave import state
        g=Grid(400); a=1e-5; t=.6; z=g.evolve(a,t); ref=np.array([state(t,r,a)[0] for r in g.r]); self.assertLess(np.max(abs(z['q']-ref))/a,.005)
    def test_convergence(self):
        a=Grid(100).evolve(.04,.6); b=Grid(200).evolve(.04,.6); c=Grid(400).evolve(.04,.6)
        e1=max(abs(a['q']-b['q'][::2])); e2=max(abs(b['q']-c['q'][::2])); self.assertGreater(e1/e2,2.8)
    def test_mass_convergence(self):
        a=Grid(100).evolve(.04,.8); b=Grid(200).evolve(.04,.8)
        err=lambda z:max(abs(z['mass']-z['mass'][0]))
        self.assertLess(err(b),err(a)/2)
    def test_flux_convergence(self):
        a=Grid(100).evolve(.04,.8); b=Grid(200).evolve(.04,.8); self.assertLess(abs(b['flux_residual']),abs(a['flux_residual'])/2)
    def test_sign_symmetry(self):
        g=Grid(80); a=g.evolve(.03,.4); b=g.evolve(-.03,.4); np.testing.assert_array_equal(a['q'],-b['q']); np.testing.assert_array_equal(a['mass'],b['mass'])
    def test_backreaction(self):
        g=Grid(100); a=g.evolve(.05,.5); b=g.evolve(.00001,.5); self.assertGreater(max(abs(a['q']/.05-b['q']/.00001)),.001)
    def test_zero_time(self):
        g=Grid(80); a=g.evolve(.03,0); np.testing.assert_array_equal(a['q'],Profile(.03).field(g.r)[0]); self.assertEqual(a['steps'],0)
    def test_lapse_and_compactness(self):
        g=Grid(100).evolve(.05,.6); z=g['geometry']; self.assertTrue(np.all(z['v']>0)); self.assertTrue(np.all(z['v']<=1)); self.assertTrue(np.all(z['C']>=0)); self.assertLess(max(z['C']),.2)
    def test_invalid_grid(self):
        for n,r in [(10,4),(40,20),(200,float('nan')),(100,1)]:
            with self.assertRaises(ValueError): Grid(n,r)
    def test_invalid_evolution(self):
        g=Grid(80)
        for a,t,c in [(.2,.2,.2),(.03,4,.2),(.03,.2,.8),(.03,-1,.2),(.03,.2,float('nan'))]:
            with self.assertRaises(ValueError): g.evolve(a,t,c)
    def test_invalid_data(self):
        g=Grid(80)
        with self.assertRaises(ValueError): g.geometry([0],[0])
        with self.assertRaises(ValueError): g.geometry(np.full(81,np.nan),np.zeros(81))
    def test_strong_field_rejected(self):
        g=Grid(100)
        with self.assertRaises(ValueError): g.geometry(Profile(1).field(g.r)[0],np.zeros(101))
    def test_radial_constraints(self):
        errors=[]
        for n in (200,400,800):
            g=Grid(n); z=g.evolve(.04,.3); a=z['geometry']; r=g.r; m=a['m']; v=a['v']; C=a['C']; W=a['phi_r']**2+z['p']**2
            mask=(r>.1)&(r<1.6)
            em=max(abs(np.gradient(m,g.h)[mask]-(2*np.pi*r*r*(1-C)*W)[mask]))
            ev=max(abs(np.gradient(np.log(v),g.h)[mask]-C[mask]/(r[mask]*(1-C[mask]))))
            errors.append(np.array([em,ev]))
        self.assertTrue(np.all(errors[2]<errors[1]/3))
        self.assertTrue(np.all(errors[2]<5e-6))
    def test_mass_monotonic_in_radius(self):
        z=Grid(100).evolve(.04,.6); self.assertGreaterEqual(min(np.diff(z['geometry']['m'])),-1e-14)
    def test_time_refinement(self):
        g=Grid(100); a=g.evolve(.04,.4,.3); b=g.evolve(.04,.4,.15); c=g.evolve(.04,.4,.075)
        e1=max(abs(a['q']-b['q'])); e2=max(abs(b['q']-c['q'])); self.assertGreater(e1/e2,8)
    def test_center_laplacian(self):
        # q(r)=r² has flat-space spherical Laplacian 6 at r=0.
        g=Grid(200); q=1e-6*g.r**2; p=np.zeros_like(q); _,dp=g.rhs(q,p); self.assertAlmostEqual(dp[0]/1e-6,6,places=7)
    def test_zero_field_metric(self):
        g=Grid(80); q=np.zeros_like(g.r); a=g.geometry(q,q); np.testing.assert_array_equal(a['a'],1); np.testing.assert_array_equal(a['alpha'],1)
