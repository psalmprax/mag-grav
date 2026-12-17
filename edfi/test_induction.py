import unittest
from math import pi, exp
from scipy.integrate import quad
from edfi.induction import (MU0, pipe_drag, pipe_terminal, loop_response,
                            reflection_ratio, halfspace)


class TestInduction(unittest.TestCase):
    def test_pipe_independent_integral(self):
        m,a,t,s = .1,.02,.001,5.8e7
        f = lambda z: (3*MU0*m*a*a*z/(2*(a*a+z*z)**2.5))**2*s*t/(2*pi*a)
        self.assertAlmostEqual(pipe_drag(m,a,t,s), quad(f,-1,1,epsabs=1e-13)[0], places=9)

    def test_pipe_scaling(self):
        k = pipe_drag(1,.02,.001,1e6)
        self.assertAlmostEqual(pipe_drag(-2,.02,.001,1e6)/k,4)
        self.assertAlmostEqual(pipe_drag(1,.04,.001,1e6)/k,1/16)
        self.assertAlmostEqual(k*pipe_terminal(.1,k),.981)

    def test_loop_force_and_energy(self):
        r = loop_response(1000,2,.001,-.003,.01,.5)
        self.assertGreater(r.force_source,0)
        self.assertEqual(r.force_source+r.force_receiver,0)
        self.assertAlmostEqual(r.power_input,r.power_heat,places=14)
        self.assertGreater(r.power_heat,0)

    def test_loop_polarity_and_dc(self):
        a = loop_response(1000,2,.001,-.003,.01,.5)
        b = loop_response(1000,-2,.001,-.003,.01,.5)
        self.assertEqual(a.force_source,b.force_source)
        self.assertEqual(loop_response(0,2,.001,-.003,.01,.5).force_source,0)
        self.assertAlmostEqual(loop_response(1e9,2,.001,-.003,.01,.5).force_source,.0006)

    def test_halfspace_limits(self):
        self.assertEqual(reflection_ratio(0),(0.,0.))
        vals = [reflection_ratio(p)[0] for p in (1e-8,1e-4,1,100,1e8)]
        self.assertTrue(all(0<x<1 for x in vals))
        self.assertEqual(vals,sorted(vals))
        self.assertGreater(vals[-1],.998)

    def test_reflection_independent_formula(self):
        for p in (.001,1,100):
            v,_ = reflection_ratio(p)
            f = lambda x: -( (x-complex(x*x,p)**.5)/(x+complex(x*x,p)**.5) ).real*x**3*exp(-x)/6
            self.assertAlmostEqual(v,quad(f,0,50,epsabs=1e-13)[0],places=11)

    def test_halfspace_force_scaling(self):
        f,i,e = halfspace(1,.5,1000,1.)
        g,j,_ = halfspace(2,.5,1000,1.)
        self.assertAlmostEqual(g,4*f)
        self.assertAlmostEqual(j,4*i)
        self.assertTrue(0<e<f<i)
        self.assertGreater(halfspace(1,.5,1000,5.8e7)[0],f)

    def test_invalid_domains(self):
        for call in (lambda: pipe_drag(1,1,.2,1), lambda: pipe_terminal(1,0),
                     lambda: loop_response(-1,1,1,1,1,1), lambda: reflection_ratio(-1),
                     lambda: halfspace(1,1,1e9,1),lambda: halfspace(1,1,1000,1e-12)):
            with self.assertRaises(ValueError): call()
