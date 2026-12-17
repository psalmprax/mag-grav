import unittest
from dataclasses import replace
from fractions import Fraction as F
import numpy as np
from self_lift.hermitian_response import bounds, realify, replay


class TestHermitianResponse(unittest.TestCase):
    def test_complex_rotated_ground(self):
        h = ((1, (0, -1)), ((0, 1), 1))
        q = ((0, (0, 1)), ((0, -1), 0))
        c = bounds(h, q, F(1,4))
        self.assertEqual(c.lower.lower, F(3,4))
        self.assertEqual(-c.negative_upper.lower, 1)
        self.assertTrue(replay(h, q, F(1,4), c))

    def test_adaptive_multiplier(self):
        h = ((0, 0), (0, F(1,16)))
        q = ((1, 0), (0, -1))
        c0 = bounds(h, q, F(1,64), rounds=0)
        c = bounds(h, q, F(1,64), rounds=6)
        self.assertGreater(c.lower.lower, c0.lower.lower)
        self.assertGreater(c.lower.lower, F(49,100))
        self.assertTrue(replay(h, q, F(1,64), c))

    def test_realification_spectrum(self):
        a = ((2, (1, 3)), ((1, -3), -1))
        expected = np.repeat(np.linalg.eigvalsh([[2,1+3j],[1-3j,-1]]), 2)
        np.testing.assert_allclose(np.linalg.eigvalsh(np.array(realify(a), float)), expected)

    def test_tampering(self):
        h = ((0,0),(0,1)); q = ((1,0),(0,-1)); e = F(1,4)
        c = bounds(h,q,e)
        self.assertFalse(replay(h,q,e,replace(c,lower=replace(c.lower,lower=c.lower.lower+1))))
        self.assertFalse(replay(h,q,2*e,c))
        self.assertFalse(replay(h,q,e,replace(c,negative_upper=None)))

    def test_validation(self):
        for a in (((0,(0,1)),((0,1),0)), (((0,1),),), ((1.0,),), ((True,),)):
            with self.assertRaises(ValueError): realify(a)
        with self.assertRaises(ValueError): bounds(((0,),),((0,),),0,rounds=-1)
        with self.assertRaises(ValueError): bounds(((0,),),((0,0),(0,0)),0)
        with self.assertRaises(ValueError): bounds(((0,),),((0,),),-1)

    def test_sampled_complex_states(self):
        h = ((0,0),(0,1)); q = ((1,(0,1)),((0,-1),-1)); e = F(1,4)
        c = bounds(h,q,e)
        for t in np.linspace(0, .25, 7):
            for phase in np.linspace(0,2*np.pi,13):
                v = np.array([np.sqrt(1-t),np.sqrt(t)*np.exp(1j*phase)])
                val = float((v.conj() @ np.array([[1,1j],[-1j,-1]]) @ v).real)
                self.assertLessEqual(float(c.lower.lower)-1e-12,val)
                self.assertLessEqual(val,-float(c.negative_upper.lower)+1e-12)
