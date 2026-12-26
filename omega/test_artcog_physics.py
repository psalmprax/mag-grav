import unittest
import random
from decimal import localcontext
from decimal import Decimal as D
from omega.artcog_physics import observation_bounds, ratio_bounds, paired_bounds, classify, study

class PairedTests(unittest.TestCase):
    def test_amplitude_one(self):
        lo,hi=observation_bounds(1,(1,1),(1,1))
        self.assertAlmostEqual(float(lo),float(D(-1).exp()))
        self.assertAlmostEqual(float(hi),float(D(-1).exp()))
    def test_shared_gain_invariance(self):
        a=paired_bounds(1,(1,1),(2,2),(1,1))
        b=paired_bounds(1,(1,1),(2,2),(.8,1.2))
        self.assertAlmostEqual(float(a[0]),float(b[0]))
        self.assertAlmostEqual(float(a[1]),float(b[1]))
    def test_reset_control(self):
        shared=paired_bounds(1,(1,1),(2,2),(.8,1.2))
        independent=paired_bounds(1,(1,1),(2,2),(.8,1.2),shared=False)
        self.assertGreater(shared[0],independent[0])
        self.assertLess(shared[1],independent[1])
    def test_unresolved(self):
        self.assertIsNone(ratio_bounds((1,2),(-1,1)))
        self.assertIsNone(paired_bounds(1,(1,1),(2,2),(0,1)))
    def test_endpoints(self):
        self.assertEqual(classify(1,[(D(0),D(1)),(D(1),D(2))]),(0,1))
    def test_invalid_times(self):
        with self.assertRaises(ValueError):paired_bounds(1,(1,2),(2,3),(1,1))
        with self.assertRaises(ValueError):observation_bounds(float("nan"),(1,2),(1,1))
    def test_interior_controls(self):
        rng=random.Random(2512)
        with localcontext() as ctx:
            ctx.prec=100
            for rate in map(D,(".8","1","1.2")):
                for _ in range(250):
                    d=lambda a,b:D(str(rng.uniform(a,b)))
                    a=d(.81,1.21); t=d(.98,1.02); u=d(1.98,2.02)
                    e=d(-.001,.001); f=d(-.001,.001)
                    lo,hi=paired_bounds(rate,(.98,1.02),(1.98,2.02),(.81,1.21),.001)
                    ratio=(a*(-rate*u).exp()+f)/(a*(-rate*t).exp()+e)
                    self.assertLessEqual(lo,ratio)
                    self.assertLessEqual(ratio,hi)
    def test_fixture(self):
        rows=study()["study"]
        self.assertTrue(all(row["incorrect"]==0 for row in rows))
        self.assertTrue(any(row["shared_unique"]>row["independent_unique"] for row in rows))
        self.assertTrue(any(row["reset_exclusions"]>0 for row in rows))
if __name__ == "__main__":unittest.main()
