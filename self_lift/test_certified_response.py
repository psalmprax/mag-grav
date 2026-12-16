import unittest
from dataclasses import replace
from fractions import Fraction as F
import numpy as np
from self_lift.certified_response import (psd, spectral_bracket, lower_certificate,
    charge_bounds, synthetic_pair, verify)


class TestCertifiedResponse(unittest.TestCase):
    def test_singular_psd(self):
        self.assertTrue(psd(((1,1),(1,1))))
        self.assertTrue(psd(((0,0),(0,1))))
        self.assertFalse(psd(((0,1),(1,0))))
        self.assertFalse(psd(((1,2),(2,1))))

    def test_exact_zero(self):
        self.assertEqual(spectral_bracket(((0,0),(0,2))), (0,0))

    def test_near_zero(self):
        e = F(1,10**40)
        self.assertFalse(psd(((1,1),(1,1-e))))
        self.assertTrue(psd(((1,1),(1,1+e))))

    def test_random_spectral_brackets(self):
        rng = np.random.default_rng(42)
        for n in (2,4,8):
            for _ in range(8):
                a = rng.integers(-4,5,size=(n,n)); a = a+a.T
                lo, hi = spectral_bracket(a.tolist())
                v = np.linalg.eigvalsh(a)[0]
                self.assertLessEqual(float(lo)-1e-10,v)
                self.assertGreaterEqual(float(hi)+1e-10,v)

    def test_pair_exclusion(self):
        h,q = synthetic_pair()
        c = lower_certificate(h,q,F(1,4))
        self.assertGreater(c.lower,0)
        self.assertTrue(verify(h,q,F(1,4),c))
        self.assertLess(lower_certificate(h,q,2).lower,0)

    def test_tampering(self):
        h,q = synthetic_pair(); c = lower_certificate(h,q,F(1,4))
        self.assertFalse(verify(h,q,F(1,4),replace(c,lower=c.lower+1)))
        self.assertFalse(verify(h,q,F(1,4),replace(c,spectral_lower=c.spectral_lower+100,lower=c.lower+100)))
        self.assertFalse(verify(h,q,1,c))
        self.assertFalse(verify(h,q,F(1,4),replace(c,ground_upper=-1)))

    def test_degenerate_ground(self):
        h=((0,0),(0,0)); q=((1,0),(0,-1))
        self.assertEqual(lower_certificate(h,q,0).lower,-1)

    def test_mixed_complex_states(self):
        h,q = synthetic_pair(); H=np.array(h,dtype=float); Q=np.array(q,dtype=float)
        rng=np.random.default_rng(8)
        for budget in (F(1,4), F(1), F(2)):
            lo, neg = charge_bounds(h,q,budget)
            for _ in range(100):
                a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
                rho=a@a.conj().T; rho/=np.trace(rho)
                e=float(np.trace(rho@H).real)
                # Mix toward the exact zero-energy ground to enforce budget.
                if e>float(budget):
                    rho*=float(budget)/e; rho[0,0]+=1-np.trace(rho)
                val=float(np.trace(rho@Q).real)
                self.assertLessEqual(float(lo.lower)-1e-12,val)
                self.assertLessEqual(val,-float(neg.lower)+1e-12)

    def test_invalid_inputs(self):
        h,q=synthetic_pair()
        for args in ((h,q,-1),(h,q,.25),(h,((1,),),0)):
            with self.assertRaises(ValueError): lower_certificate(*args)
        with self.assertRaises(ValueError): lower_certificate(h,q,0,multipliers=(-1,))
        with self.assertRaises(ValueError): psd(((1,2),(0,1)))
        with self.assertRaises(ValueError): spectral_bracket(h,bits=0)
