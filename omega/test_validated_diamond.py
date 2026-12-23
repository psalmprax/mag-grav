import unittest
from fractions import Fraction as Q
import numpy as np
from omega.validated_diamond import integrate,cover_rate,replay_cover,interval,pi_interval,mul,sqrt_q,S
from omega.phase_design import simulate

class DiamondTests(unittest.TestCase):
    def test_rounding(self):
        self.assertEqual(interval(Q(-1,3)),(-((S+2)//3),-(S//3)))
        self.assertEqual(mul(interval(-2,3),interval(-4,5)),interval(-12,15))
        lo,hi=sqrt_q(Q(1,40))
        self.assertLessEqual(Q(lo,S)**2,Q(1,40))
        self.assertGreaterEqual(Q(hi,S)**2,Q(1,40))
        p=Q('3.1415926535897932384626433832795028841971693993751')
        self.assertTrue(pi_interval()[0]<p*S<pi_interval()[1])
    def test_reference(self):
        phi=(Q(3,5),Q(4,5))
        r=integrate(T=4,phase=phi)
        ref=simulate(4,.5,.002,np.array([np.arctan2(.8,.6)]),np.array([1.]))
        for k,v in zip(('target','signed_work','loss'),ref[:3]):
            lo,hi=[float(Q(x,S)) for x in r[k]]
            # Independent RK4 is not an interval proof. Check agreement
            # within its own observed discretization tolerance.
            self.assertLess(abs((hi+lo)/2-v[0]),2e-8)
            self.assertLess(hi-lo,1e-8)
    def test_bounds_and_fail_closed(self):
        r=integrate(T=4,rate=('.999999','1.000001'))
        for rate in (.999999,1.000001):
            ref=simulate(4,.5,.002,np.array([0.]),np.array([rate]))
            for k,v in zip(('target','loss'),(ref[0],ref[2])):
                lo,hi=[float(Q(x,S)) for x in r[k]]
                self.assertLessEqual(lo,v[0])
                self.assertGreaterEqual(hi,v[0])
        with self.assertRaises(ArithmeticError):integrate(T=4,max_steps=1)
        with self.assertRaises(ValueError):integrate(phase=(1,1))

    def test_cover(self):
        r=cover_rate(('.8','1.2'),T=2,max_width=Q(1,10),cells=1)
        self.assertEqual(r['status'],'covered')
        self.assertIn('hull',r)
        self.assertEqual(replay_cover(r),1)
        r['cells'][0]['enclosure']['target']=(0,0)
        with self.assertRaises(ArithmeticError): replay_cover(r)
        r=cover_rate(('.8','1.2'),T=2,max_width=Q(1,10**18),cells=1)
        self.assertEqual(r['status'],'unresolved')
        self.assertNotIn('hull',r)
