import math
import unittest
from scipy.integrate import quad
from self_lift.field_exchange import Exchange, inverse, shell_factor


class TestExchange(unittest.TestCase):
    def setUp(self):
        self.e=inverse(1,1000,1,1,.01,10,100,1.02,1,1e7)
        self.d=1.02

    def test_shell_factor(self):
        self.assertEqual(shell_factor(0),1)
        self.assertAlmostEqual(shell_factor(1e-12),1,places=11)
        self.assertAlmostEqual(shell_factor(1000),.0005)

    def test_shell_quadrature(self):
        e=self.e; d=self.d
        def average(r,a):
            return quad(lambda t: math.exp(-e.mu*math.sqrt(r*r+a*a-2*r*a*t))/math.sqrt(r*r+a*a-2*r*a*t),-1,1,epsabs=1e-12)[0]/2
        value=quad(lambda t: average(math.sqrt(d*d+e.a**2+2*d*e.a*t),e.R),-1,1,epsabs=1e-12)[0]/2
        self.assertAlmostEqual(e.kernel(d),e.G*value,places=10)

    def test_inverse(self):
        e=self.e; d=self.d
        grad,H=e.derivatives(d,1)
        self.assertLess(max(map(abs,grad)),1e-8)
        self.assertLess(e.q,0)
        self.assertAlmostEqual(e.relaxed(d),1)
        self.assertGreater(e.screen(d,1)['relaxed'],0)

    def test_ledger(self):
        for s in [-2,0,1,2]:
            E=self.e.ledger(self.d,s)
            self.assertGreaterEqual(E['field'],0)
            self.assertAlmostEqual(E['field']+E['source']+E['spring']+E['gravity'],E['total'])

    def test_derivatives(self):
        e=self.e; d=1.05; s=.8; h=1e-5
        grad,H=e.derivatives(d,s)
        # Avoid cancellation of the constant Earth self term and large spring energy.
        def U(r,t): return -e.G*e.M*e.m/r-e.kernel(r)*e.Q*e.q*t-e.self_coefficient*t*t/2+e.k*(t-e.b)**2/2
        self.assertAlmostEqual((U(d+h,s)-U(d-h,s))/(2*h),grad[0],delta=1e-4)
        self.assertAlmostEqual((U(d,s+h)-U(d,s-h))/(2*h),grad[1],delta=1e-4)
        gp=e.derivatives(d+h,s)[0]; gm=e.derivatives(d-h,s)[0]
        self.assertAlmostEqual((gp[0]-gm[0])/(2*h),H[0],delta=1e-3)
        self.assertAlmostEqual((gp[1]-gm[1])/(2*h),H[1],delta=1e-3)

    def test_stiffness_formula(self):
        e=self.e; d=self.d; F=e.G*e.M*e.m/d**2
        expected=F*e.mu**2*d/(1+e.mu*d)-F**2/e.effective_k
        self.assertAlmostEqual(e.screen(d,1)['relaxed'],expected)

    def test_massless(self):
        e=inverse(1,1000,1,1,.01,0,100,1.02,1,1e7)
        self.assertAlmostEqual(e.q,-10)
        self.assertAlmostEqual(e.screen(1.02,1)['clamped'],0)
        self.assertLess(e.screen(1.02,1)['relaxed'],0)

    def test_sign(self):
        e=Exchange(1,1000,1,1,.01,10,100,1,1e7,1)
        self.assertLess(e.screen(1.02,1)['radial_force'],0)

    def test_reject(self):
        with self.assertRaises(ValueError): self.e.kernel(1.01)
        with self.assertRaises(ValueError): inverse(1,1000,1,1,.01,10,100,1.02,1,1)
        with self.assertRaises(ValueError): shell_factor(-1)
        with self.assertRaises(ValueError): inverse(1,1000,1,1,.01,10,0,1.02,1,1e7)
