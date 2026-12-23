from decimal import Decimal, localcontext
from fractions import Fraction as Q
import unittest
import numpy as np
from omega.phase_design import simulate
from omega.continuous_energy import bounds, boxes, decay, ledger, TIMES, SCALE


class ContinuousTests(unittest.TestCase):
    def test_outward(self):
        with localcontext() as c:
            c.prec = 70
            for i in [0,1,13,50,51,200,1010,90000]:
                a, b = decay(Q(i,100))
                want = (-Decimal(i)/100).exp()
                self.assertLessEqual(Decimal(a.numerator)/a.denominator, want)
                self.assertGreaterEqual(Decimal(b.numerator)/b.denominator, want)
                self.assertLess(b-a, Q(1,10**18))

    def test_driven(self):
        rng = np.random.default_rng(42)
        for duration, overlap in ((24,.75),(17,.375)):
            loss = rng.uniform(.8,1.2,32)
            seed = rng.uniform(.98,1.02,32)
            u, _, lost, delayed, residual = simulate(duration,overlap,.02,
                rng.uniform(-5,5,32),loss,seed_scale=seed,read_delay=rng.uniform(95,105,32))
            r = ledger(str(duration*(2-overlap)),('.8','1.2'),('.98','1.02'),delay=(95,105))
            for key, values in [('lower_modes',u),('loss',lost),('delayed',delayed)]:
                self.assertGreaterEqual(values.min()*SCALE, r[key][0])
                self.assertLessEqual(values.max()*SCALE, r[key][1])
            self.assertLess(residual, 2e-6)

    def test_extremes(self):
        lo, hi, _, target = boxes(rates=7,preparations=3,power='0.00001')
        for s in range(len(target)):
            i, j = divmod(s,3)
            for k, t in enumerate(TIMES):
                for sign in (-1,1):
                    a = .98+.04*(j+(sign>0))/3
                    rate = .8+.4*(i+(sign<0))/7
                    v = 4*a*a
                    if t:
                        v *= np.exp(-.004*rate*(t-sign*5))
                        v += sign*(.1000261+.001+.0005+.00001*(t+5))
                    else:
                        v += sign*.002
                    self.assertLessEqual(lo[k][s], round(v*SCALE))
                    self.assertGreaterEqual(hi[k][s], round(v*SCALE))

    def test_input(self):
        for kwargs in (dict(power='-1'),dict(jitter=100),dict(rates=1025),dict(noise=.1)):
            with self.assertRaises(ValueError):
                boxes(**kwargs)
        with self.assertRaises(ValueError):
            bounds(('2','1'))
