import unittest
from fractions import Fraction as Q
import numpy as np
from scipy.integrate import solve_ivp
from omega.action import *


def truth(r,s):
    return -1/r**2+2*s/r**3,-1/r**2-6*s+4


def data(lab,pairs):
    return [Sample(lab,str(i),r,s,*truth(r,s)) for i,(r,s) in enumerate(pairs)]


class TestAction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a=data('train',[(Q(r),Q(s,4)) for r in (1,2,3) for s in (1,2,3)])
        cls.b=data('holdout',[(Q(4),Q(1,3)),(Q(5),Q(2,3)),(Q(3,2),Q(1,5))])
        cls.p=propose(cls.a)
        cls.c=(((-2,1),Q(1)),((0,1),Q(-4)),((0,2),Q(3)))

    def test_recovery(self):
        self.assertEqual(self.p['tested'],834)
        self.assertEqual(self.p['candidates'],(self.c,))
        self.assertEqual(replay(self.a,self.b,self.p),((self.c,dict(training=True,holdout=True,mixed_derivatives=True,physical_success=False)),))

    def test_rejection(self):
        b=[Sample('holdout','x',4,Q(1,3),99,99)]
        self.assertFalse(certify(self.c,self.a,b)['holdout'])
        with self.assertRaises(ValueError): replay(self.a,self.b,dict(self.p,tested=0))
        with self.assertRaises(ValueError): certify(self.c,self.a,self.a)

    def test_equilibrium(self):
        a=equilibrium(self.c,1,Q(1,2))
        self.assertEqual(a['hessian'],((1,-2),(-2,6)))
        self.assertEqual(a['determinant'],2)
        self.assertEqual(a['relaxed_radial_stiffness'],Q(1,3))
        self.assertTrue(a['strict_local_minimum'])
        self.assertFalse(equilibrium(self.c,2,Q(1,2))['strict_local_minimum'])

    def test_action(self):
        a=action(self.c)
        self.assertEqual(a['translation_residual'],0)
        self.assertNotEqual(a['forces'][2],0)

    def test_unseen_trajectory(self):
        u=potential(self.c); f=sp.lambdify((R,S),[-sp.diff(u,R),-sp.diff(u,S)],'numpy')
        y0=[1.02,.49,0.,0.]; times=np.linspace(0,5,101)
        def run(force):
            return solve_ivp(lambda t,y:[y[2],y[3],*force(y[0],y[1])],(0,5),y0,t_eval=times,rtol=1e-10,atol=1e-12).y
        a=run(f); b=run(truth)
        np.testing.assert_allclose(a,b,atol=1e-9,rtol=1e-8)
        E=sp.lambdify((R,S),u,'numpy')(a[0],a[1])+(a[2]**2+a[3]**2)/2
        self.assertLess(np.max(abs(E-E[0])),1e-9)
        self.assertTrue(np.all((a[1]>0)&(a[1]<1)))

    def test_domains(self):
        with self.assertRaises(ValueError): Sample('a','1',1,.5,0,0)
        with self.assertRaises(ValueError): equilibrium(self.c,1,0)
        with self.assertRaises(ValueError): potential((((0,0),Q(1)),))
        self.assertIsNone(fit([[Q(1),Q(1)],[Q(2),Q(2)]],[Q(1),Q(2)]))

    def test_null_baseline(self):
        a=[Sample('a',str(r),r,0,-Q(1,r*r),0) for r in (1,2,3)]
        b=[Sample('b','1',4,1,-Q(1,16),0)]
        p=propose(a)
        self.assertIn((),p['candidates'])
        self.assertTrue(certify((),a,b)['holdout'])

    def test_measurement_plan(self):
        a=measurement_plan([(),self.c],[(1,Q(1,2)),(2,Q(1,2))],Q(1,10))
        self.assertEqual(a[0],(1,Q(1,2),Q(1),True))
        self.assertEqual(a[1],(2,Q(1,2),Q(3,4),True))
        self.assertFalse(measurement_plan([(),()],[(1,Q(1,2))],0)[0][-1])
