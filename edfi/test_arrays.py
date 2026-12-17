import unittest
import numpy as np
from edfi.arrays import ArrayModel, example


class TestArrays(unittest.TestCase):
    def test_single_loop(self):
        w=1000.; i=2.; m=.001; g=-.003; l=.01; r=.5
        a=ArrayModel(w,[[.02]],[[l]],[[m]],[[g]],[[.2]],[[r]])
        x=a.evaluate([i]); j=-1j*w*m*i/(r+1j*w*l)
        self.assertAlmostEqual(x.secondary[0],j)
        self.assertAlmostEqual(x.force,.5*g*(i*j.conjugate()).real)
        self.assertAlmostEqual(x.input_power,.5*(.2*i*i+r*abs(j)**2))

    def test_resonance_zero_force(self):
        a=ArrayModel(1000,[[.02]],[[.01]],[[.001]],[[-.003]],[[.2]],[[.5]],[[10000]])
        r=a.evaluate([2]); self.assertAlmostEqual(r.force,0)
        self.assertGreater(r.secondary_heat,0)

    def test_phase_and_balance(self):
        a=example(tuned=True); x=np.array([1+2j,3-4j]); r=a.evaluate(x)
        y=a.evaluate(x*np.exp(.73j))
        self.assertAlmostEqual(r.force,y.force)
        self.assertAlmostEqual(r.input_power,y.input_power)
        self.assertEqual(r.force+r.reaction,0)
        self.assertAlmostEqual(r.input_power,r.primary_heat+r.secondary_heat)

    def test_optimum_random(self):
        a=example(tuned=True); i,r,b,res=a.optimum(1)
        self.assertAlmostEqual(r.input_power,1)
        self.assertAlmostEqual(r.force,b)
        self.assertLess(res,1e-12)
        rng=np.random.default_rng(42)
        for _ in range(500):
            x=rng.normal(size=2)+1j*rng.normal(size=2); v=a.evaluate(x)
            self.assertLessEqual(v.force/v.input_power,b+1e-12)
        self.assertGreaterEqual(b,a.optimum(1,in_phase=True)[2])

    def test_scaling(self):
        a=example(); i,r,b,_=a.optimum(3)
        j,s,c,_=a.optimum(12)
        self.assertAlmostEqual(s.force,4*r.force)
        self.assertAlmostEqual(b,c)

    def test_no_coupling(self):
        a=ArrayModel(1,[[1]],[[1]],[[0]],[[1]],[[1]],[[1]])
        self.assertEqual(a.optimum(1)[1].force,0)

    def test_invalid(self):
        with self.assertRaises((ValueError,np.linalg.LinAlgError)):
            ArrayModel(1,[[1]],[[1]],[[2]],[[1]],[[1]],[[1]])
        with self.assertRaises((ValueError,np.linalg.LinAlgError)):
            ArrayModel(1,[[1]],[[1]],[[0]],[[1]],[[0]],[[1]])
        with self.assertRaises(ValueError):
            ArrayModel(1,[[1]],[[1]],[[0]],[[1]],[[1]],[[1]],[[-1]])
        with self.assertRaises(ValueError): example().evaluate([1])
        with self.assertRaises(ValueError): example().optimum(0)

    def test_independent_cycle_average(self):
        a=example(tuned=True); i=np.array([2+1j,-1+3j]); r=a.evaluate(i)
        t=np.arange(4096)*2*np.pi/4096
        p=(i[:,None]*np.exp(1j*t)).real
        q=(r.secondary[:,None]*np.exp(1j*t)).real
        g=np.array([[-.003,-.001],[-.0005,-.004]])
        self.assertAlmostEqual(np.mean(np.sum(p*(g@q),axis=0)),r.force)
        self.assertAlmostEqual(np.mean(np.sum(p*(r.voltage[:,None]*np.exp(1j*t)).real,axis=0)),r.input_power)
