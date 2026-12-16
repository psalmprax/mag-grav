import math
import unittest
import numpy as np
from fractions import Fraction
from self_lift.material_response import TwoLevel, closed_energy_ledger


class TestMaterialResponse(unittest.TestCase):
    def setUp(self):
        self.m = TwoLevel((0.,.2,2.),(.5,.4,-.3))

    def test_spectral_range(self):
        np.testing.assert_allclose(self.m.charge_range(),np.linalg.eigvalsh([[.5,.4],[.4,-.3]]))

    def test_ground_against_eigensolver(self):
        for phi in (-10,-1,0,1,10):
            Q=np.array([[.5,.4],[.4,-.3]])
            e,v=np.linalg.eigh(np.array([[0,.2],[.2,2.]])+phi*Q)
            g=self.m.ground(phi)
            self.assertAlmostEqual(g.energy,e[0]); self.assertAlmostEqual(g.gap,e[1]-e[0])
            self.assertAlmostEqual(g.charge,v[:,0]@Q@v[:,0])

    def test_derivatives(self):
        for phi in (-1,0,1):
            h=1e-5; g=self.m.ground(phi); a=self.m.ground(phi-h); b=self.m.ground(phi+h)
            self.assertAlmostEqual((b.energy-a.energy)/(2*h),g.charge,places=8)
            self.assertAlmostEqual((b.charge-a.charge)/(2*h),g.susceptibility,places=8)
            self.assertLessEqual(g.susceptibility,0)

    def test_positive_operator_no_reversal(self):
        m=TwoLevel((0,.2,2),(2,.4,1))
        for phi in (-10,0,10):
            self.assertEqual(m.reversal_screen(phi,100),'negative_charge_excluded_under_model')

    def test_negative_operator(self):
        m=TwoLevel((0,.2,2),(-2,.4,-1))
        self.assertEqual(m.reversal_screen(0,100),'negative_charge_required_under_model')

    def test_budget_zero_and_saturation(self):
        g=self.m.ground(0)
        np.testing.assert_allclose(self.m.charge_interval(0,0),(g.charge,g.charge))
        lo,hi=self.m.charge_interval(0,100)
        np.testing.assert_allclose((lo,hi),self.m.charge_range())

    def test_energy_interval_random_states(self):
        rng=np.random.default_rng(42); Q=np.array([[.5,.4],[.4,-.3]])
        for phi in (-2,0,2):
            H=np.array([[0,.2],[.2,2.]])+phi*Q
            g=self.m.ground(phi)
            for _ in range(100):
                A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
                rho=A@A.conj().T; rho/=np.trace(rho)
                E=max(0.,float(np.trace(rho@H).real-g.energy)); q=float(np.trace(rho@Q).real)
                lo,hi=self.m.charge_interval(phi,E)
                self.assertLessEqual(lo-1e-12,q); self.assertLessEqual(q,hi+1e-12)

    def test_indefinite_charge_not_sufficient(self):
        m=TwoLevel((0,0,2),(1,0,-1))
        self.assertEqual(m.reversal_screen(0,0),'negative_charge_excluded_under_model')
        self.assertEqual(m.reversal_screen(0,2),'negative_charge_not_excluded_not_demonstrated')

    def test_degenerate_rejected(self):
        m=TwoLevel((0,0,0),(1,0,-1))
        with self.assertRaises(ValueError): m.ground(0)

    def test_ledger(self):
        r=closed_energy_ledger(1000000,10,500000)
        self.assertEqual(r['reservoir_after']+r['material_after'],1000010)
        self.assertEqual(r['material_mass_delta'],Fraction(500000,299792458**2))
        self.assertEqual(r['total_mass_delta'],0)
        self.assertEqual(closed_energy_ledger(10,20,-5)['material_after'],15)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError): self.m.charge_interval(0,-1)
        with self.assertRaises(ValueError): self.m.ground(math.inf)
        with self.assertRaises(ValueError): closed_energy_ledger(10,20,11)
        with self.assertRaises(ValueError): closed_energy_ledger(10,20,-21)
        with self.assertRaises(ValueError): TwoLevel((0,0,math.nan),(1,0,-1))
