"""Independent exact box-corner oracle for generic declared affine balances."""
from fractions import Fraction as Q
from itertools import product
import random
import unittest
from unittest.mock import patch
from metrology.scalable_ledger import analyze,replay
from metrology.test_scalable_ledger import record


class ExactBoundCertificateTests(unittest.TestCase):
    def test_sub_tolerance_conflicts_without_solver(self):
        tiny = Q(1,10**35)
        for rhs in (Q(1)+tiny, -tiny):
            with self.subTest(rhs=rhs):
                r=record([(rhs,{0:1})],[(0,1)])
                with patch('metrology.scalable_ledger.exact_echelon',side_effect=AssertionError), patch('metrology.scalable_ledger.lp_farkas',side_effect=AssertionError), patch('metrology.scalable_ledger.lp_feasible',side_effect=AssertionError):
                    out=analyze(r)
                    self.assertEqual(out['status'],'all_declared_models_inconsistent')
                    self.assertTrue(replay(r,out))
                    # Reject a tampered certificate without consulting either solver.
                    c=out['models'][0]['certificate']; c.pop(next(iter(c)))
                    self.assertFalse(replay(r,out))

    def test_random_exact_corner_oracle_and_boundary_controls(self):
        rng=random.Random(13790)
        for trial in range(60):
            n=1+trial%5
            bounds=[(Q(rng.randint(-9,0),3),Q(rng.randint(0,9),4)) for i in range(n)]
            a={i:Q(rng.choice((-7,-3,-1,1,3,7)),5) for i in range(n)}
            extrema=[sum(a[i]*x[i] for i in range(n)) for x in product(*bounds)]
            lo,hi=min(extrema),max(extrema)
            delta=Q(1,10**23)
            for b in (lo-delta,hi+delta):
                r=record([(b,a)],bounds)
                with patch('metrology.scalable_ledger.exact_echelon',side_effect=AssertionError), patch('metrology.scalable_ledger.lp_farkas',side_effect=AssertionError):
                    out=analyze(r)
                self.assertEqual(out['status'],'all_declared_models_inconsistent')
                self.assertTrue(replay(r,out))
            for b in (lo,hi):
                r=record([(b,a)],bounds)
                out=analyze(r)
                # Boundary equality must never be certified impossible. For
                # these exact corner fixtures it should also be feasible.
                self.assertEqual(out['status'],'some_declared_model_consistent')
                self.assertTrue(replay(r,out))

    def test_zero_coefficients_after_shared_cancellation(self):
        r=record([(0,{0:1}),(Q(1,10**30),{0:1})],[(0,1)])
        r['balances']=[{'id':'shared-cancel','terms':{'q0':1,'q1':-1}}]
        with patch('metrology.scalable_ledger.exact_echelon',side_effect=AssertionError):
            out=analyze(r)
        self.assertEqual(out['status'],'all_declared_models_inconsistent')
        self.assertTrue(replay(r,out))
        self.assertEqual(len(out['models'][0]['certificate']),1)
