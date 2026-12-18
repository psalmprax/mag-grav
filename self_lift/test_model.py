from fractions import Fraction as F
import unittest
from self_lift.model import Model, inverse, passive_force


class TestSelfLift(unittest.TestCase):
    def test_passive_reduction(self):
        self.assertEqual(passive_force(1, '11/100'), F(-11, 100))
        self.assertEqual(passive_force(2, 0), 0)
        self.assertGreater(passive_force(1, -1), 0)

    def test_inverse_stationarity(self):
        for n in range(1, 17):
            for x in (F(1), F(101, 100), F(3, 2)):
                for s in (F(1, 2), F(2)):
                    m = inverse(n, x, s, 3)
                    self.assertEqual(m.evaluate(x, s)[1], (0, 0))
                    self.assertEqual(m.relaxed_state(x), s)

    def test_inverse_square_cancellation_is_not_stable(self):
        m = inverse(1, 1, 1, 10)
        result = m.screen(1, 1)
        self.assertEqual(result['clamped_stiffness'], 0)
        self.assertEqual(result['decision'], 'unstable_radial_equilibrium')

    def test_stiffness_threshold(self):
        for n in range(2, 8):
            x, s = F(101, 100), F(3, 2)
            threshold = 1/(x*s*s*(n-1))
            for factor, expected in ((F(1, 2), 'unstable_radial_equilibrium'),
                                     (F(1), 'degenerate_needs_higher_order'),
                                     (F(2), 'strict_radial_minimum')):
                self.assertEqual(inverse(n, x, s, threshold*factor).screen(x, s)['decision'], expected)

    def test_force_balance_not_enough(self):
        m = Model(2, F(1, 2), 1, 1)
        self.assertEqual(m.evaluate(1, 1)[1][0], 0)
        self.assertEqual(m.screen(1, 1)['decision'], 'not_equilibrium')

    def test_independent_relaxed_energy(self):
        x, h, s = F(101, 100), F(1, 100000), F(1)
        m = inverse(3, x, s, 4)
        # Independently eliminate the internal coordinate from U.
        def reduced(r):
            return -1/r + m.C*m.b/r**m.n - m.C**2/(2*m.k*r**(2*m.n))
        numeric = (reduced(x+h)-2*reduced(x)+reduced(x-h))/h**2
        self.assertLess(abs(numeric-m.screen(x, s)['relaxed_stiffness']), F(1, 10**7))
        self.assertGreater(reduced(x+h), reduced(x))
        self.assertGreater(reduced(x-h), reduced(x))

    def test_disabled_interaction(self):
        m = Model(2, 0, 1, 1)
        self.assertEqual(m.screen(1, 1)['radial_force'], -1)
        self.assertEqual(m.screen(1, 1)['decision'], 'not_equilibrium')

    def test_surface_lift_sign(self):
        x = F(101, 100)
        m = inverse(2, x, 1, 4)
        self.assertGreater(m.screen(1, m.relaxed_state(1))['radial_force'], 0)
        r = F(102, 100)
        self.assertLess(m.screen(r, m.relaxed_state(r))['radial_force'], 0)

    def test_reject_inputs(self):
        for args in ((0, 1, 1, 1), (2, '9/10', 1, 1), (2, 1, 0, 1), (2, 1, 1, 0), (True, 1, 1, 1)):
            with self.assertRaises(ValueError):
                inverse(*args)
        with self.assertRaises(ValueError):
            Model(2, -1, 1, 1)
        with self.assertRaises(ValueError):
            passive_force(1.0, 0)


if __name__ == '__main__':
    unittest.main()
