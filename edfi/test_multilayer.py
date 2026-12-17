import unittest
import numpy as np
from scipy.integrate import quad
from edfi.multilayer import Layer, screen, candidates, MU0, CU, BI


class TestMultilayer(unittest.TestCase):
    def test_vacuum(self):
        r=screen([Layer('vac',.01,0,1,1,1)],100,1000)
        self.assertAlmostEqual(r.reflection,0)
        self.assertAlmostEqual(r.transmission,np.exp(-1))
        self.assertAlmostEqual(r.relative_transmission,1)
        self.assertEqual(r.input_flux,0)

    def test_split(self):
        from dataclasses import replace
        a=screen([CU],100,10000)
        b=screen([replace(CU,thickness=CU.thickness/2)]*2,100,10000)
        self.assertAlmostEqual(a.transmission,b.transmission)
        self.assertAlmostEqual(a.reflection,b.reflection)
        self.assertAlmostEqual(a.input_flux,b.input_flux)

    def test_independent_joule_integral(self):
        k,w=100,10000
        r=screen([BI],k,w,.001)
        q=np.sqrt(k*k+1j*w*MU0*BI.mur*BI.sigma)
        y=q/BI.mur
        a=r.transmission*.001
        def field(z):
            d=q*(BI.thickness-z)
            return a*(np.cosh(d)+k/y*np.sinh(d))
        p=quad(lambda z: BI.sigma*w*w*abs(field(z))**2/2,0,BI.thickness)[0]
        self.assertAlmostEqual(r.input_flux,p,places=10)

    def test_reciprocity_and_order(self):
        a=screen(candidates()['D'],100,10000)
        b=screen(candidates()['D-reverse'],100,10000)
        self.assertAlmostEqual(a.transmission,b.transmission)
        self.assertGreater(abs(a.reflection-b.reflection),1e-4)

    def test_passivity(self):
        for layers in candidates().values():
            for w in (0,10,1000,1e5):
                r=screen(layers,100,w,.001)
                self.assertGreaterEqual(r.input_flux,0)
                self.assertTrue(all(x>=-1e-10*max(r.input_flux,1e-30) for x in r.loss_per_area))
                self.assertTrue(np.isclose(sum(r.loss_per_area),r.input_flux,rtol=1e-10,atol=1e-30))

    def test_mass_and_thermal(self):
        a=screen(candidates()['A'],100,1000)
        d=screen(candidates()['D'],100,1000)
        self.assertGreater(d.areal_mass,a.areal_mass)
        self.assertGreater(d.thermal_resistance,a.thermal_resistance)
        self.assertAlmostEqual(a.areal_mass,7.765)

    def test_amplitude_scaling(self):
        a=screen([BI],100,1000,.001)
        b=screen([BI],100,1000,.002)
        self.assertAlmostEqual(a.transmission,b.transmission)
        self.assertAlmostEqual(4*a.input_flux,b.input_flux)

    def test_domains(self):
        for k,w in [(0,1),(1,-1),(1,1e9)]:
            with self.assertRaises(ValueError): screen([CU],k,w)
        with self.assertRaises(ValueError): Layer('bad',1,-1,1,1,1)
        with self.assertRaises(ValueError): screen([],1,1)
