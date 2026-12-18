import unittest
import numpy as np
from scipy.integrate import solve_ivp
from self_lift.autonomous import inverse, Autonomous


class TestAutonomous(unittest.TestCase):
    def setUp(self):
        self.m = inverse(3,1.1,1,8,8)
        self.q = np.r_[1.1,0.,0.,self.m.relaxed(1.1)]
        self.v = np.zeros(5)

    def test_equilibrium(self):
        np.testing.assert_allclose(self.m.potential_gradient(self.q)[1],0,atol=1e-14)
        self.assertAlmostEqual(self.q[3],1)

    def test_gradient(self):
        q = self.q+np.array([.01,.02,.03,.04,.05])
        eps=1e-6
        for i in range(5):
            d=np.eye(5)[i]*eps
            self.assertAlmostEqual((self.m.potential_gradient(q+d)[0]-self.m.potential_gradient(q-d)[0])/(2*eps), self.m.potential_gradient(q)[1][i],places=8)

    def test_hessian(self):
        q=self.q+np.array([.01,.02,.03,.04,.05]); eps=1e-6
        H=np.column_stack([(self.m.potential_gradient(q+d)[1]-self.m.potential_gradient(q-d)[1])/(2*eps) for d in np.eye(5)*eps])
        np.testing.assert_allclose(H,self.m.hessian(q),atol=1e-8)

    def test_angular_neutrality(self):
        eig=np.linalg.eigvalsh(self.m.hessian(self.q))
        np.testing.assert_allclose(eig[:2],0,atol=1e-14)
        self.assertGreater(eig[2],0)

    def test_finite_actuator_softens(self):
        H=self.m.hessian(self.q); a=H[0,0]-H[0,3:]@np.linalg.solve(H[3:,3:],H[3:,0])
        expected=2/1.1**3-(1/8+1/8)/1.1**4
        self.assertAlmostEqual(a,expected)
        self.assertLess(a,H[0,0]-H[0,3]**2/8)
        soft=inverse(3,1.1,1,8,.1)
        qs=np.r_[1.1,0.,0.,soft.relaxed(1.1)]
        self.assertLess(np.linalg.eigvalsh(soft.hessian(qs))[0],0)

    def test_reduced_energy(self):
        for r in (1,1.1,1.5,2):
            q=np.r_[r,0.,0.,self.m.relaxed(r)]
            self.assertAlmostEqual(self.m.reduced_potential(r),self.m.potential_gradient(q)[0])
            self.assertGreater(self.m.potential_gradient(q+[0,0,0,.2,-.1])[0],self.m.reduced_potential(r))

    def test_recoil(self):
        q=self.q.copy(); q[0]+=.01; v=np.array([.02,.03,0.,0.,0.]); center=np.array([2.,3.,4.]); w=np.array([.1,.2,.3])
        E,V,u,z=self.m.inertial_bodies(q,v,center,w); M,m=self.m.earth_mass,self.m.vehicle_mass
        np.testing.assert_allclose(V-E,q[:3]); np.testing.assert_allclose((M*u+m*z)/(M+m),w)
        np.testing.assert_allclose((M*E+m*V)/(M+m),center)
        force=-self.m.potential_gradient(q)[1][:3]; acceleration=force/self.m.masses[0]
        np.testing.assert_allclose(-m/(M+m)*acceleration,-force/M)
        np.testing.assert_allclose(M*(-force/M)+m*(force/m),0)

    def test_rotation_covariance(self):
        R=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
        q=self.q.copy(); q[0]+=.02; p=q.copy(); p[:3]=R@q[:3]
        u,g=self.m.potential_gradient(q); w,h=self.m.potential_gradient(p)
        self.assertAlmostEqual(u,w); np.testing.assert_allclose(h[:3],R@g[:3]); np.testing.assert_allclose(h[3:],g[3:])

    def test_shell_and_energy(self):
        q=self.q.copy(); q[0]+=.005; v=np.array([0.,.01,0.,0.,0.]); E=self.m.energy(q,v); L=np.cross(q[:3],v[:3])*self.m.masses[0]
        self.assertGreater(self.m.barrier_margin(q,v,1,1.2),0)
        for _ in range(2000):
            q,v=self.m.step(q,v,.01)
            self.assertTrue(1<np.linalg.norm(q[:3])<1.2)
        self.assertLess(abs(self.m.energy(q,v)-E),1e-7)
        np.testing.assert_allclose(np.cross(q[:3],v[:3])*self.m.masses[0],L,atol=1e-13)

    def test_independent_integrator(self):
        q=self.q.copy(); q[0]+=.005; v=np.array([0.,.01,0.,0.,0.]); y=np.r_[q,v]
        def rhs(t,y): return np.r_[y[5:],-self.m.potential_gradient(y[:5])[1]/self.m.masses]
        ref=solve_ivp(rhs,(0,2),y,method='DOP853',rtol=1e-12,atol=1e-13).y[:,-1]
        for _ in range(1000): q,v=self.m.step(q,v,.002)
        np.testing.assert_allclose(np.r_[q,v],ref,atol=1e-7)

    def test_reject_invalid(self):
        with self.assertRaises(ValueError): inverse(3,.9,1,8,8)
        with self.assertRaises(ValueError): Autonomous(3,1,8,0,1)
        with self.assertRaises(ValueError): self.m.step(self.q,self.v,0)
        with self.assertRaises(ValueError): self.m.potential_gradient([.9,0,0,1,1])
        with self.assertRaises(ValueError): self.m.energy(self.q,[0,0,0,0,float('nan')])
