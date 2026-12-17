import unittest
import numpy as np
from dataclasses import replace
from math import sin, pi
from omega.coupled import Model, State
from omega.relativity import static,circular,C,EARTH_MU,EARTH_R


class TestR3(unittest.TestCase):
    def test_gradient(self):
        m=Model(); z,x,Z,X=.02,.001,.031,-.003
        a,b=m.gradients(z,x,Z,X)
        self.assertAlmostEqual(a*(Z-z)+b*(X-x),m.matrix(Z,X)[0,1]-m.matrix(z,x)[0,1],places=15)
        a,b=m.gradients(z,x,z,x); e=1e-7
        self.assertAlmostEqual(a,(m.matrix(z+e,x)[0,1]-m.matrix(z-e,x)[0,1])/(2*e),places=9)
        self.assertAlmostEqual(b,(m.matrix(z,x+e)[0,1]-m.matrix(z,x-e)[0,1])/(2*e),places=9)

    def test_passive_receiver_and_impulse(self):
        m=Model(); s=State(.05,0,0,0)
        p=0.; work=0.; heat=0.
        for n in range(1000):
            old=s; s,r=m.step(s,1e-4,sin(500*(n+.5)*1e-4))
            self.assertEqual(r['source_force_N'],-r['receiver_force_N'])
            self.assertAlmostEqual(m.reduced_mass*(s.speed-old.speed),r['source_force_N']*1e-4,places=11)
            p+=r['source_force_N']*1e-4; work+=r['drive_J']; heat+=sum(r['heat_J'])
        self.assertAlmostEqual(m.energy(s),work-heat,places=10)
        self.assertAlmostEqual(p,m.reduced_mass*s.speed,places=10)
        self.assertGreater(s.speed,0)
        self.assertGreater(abs(s.deformation),0)
        self.assertGreater(s.temperature[1],300)

    def test_no_coupling(self):
        s,r=Model(mutual=0).step(State(.05,0,0,0),.001,1)
        self.assertEqual(s.speed,0); self.assertEqual(s.current[1],0); self.assertEqual(s.deformation,0)
        self.assertEqual(r['source_force_N'],0)

    def test_deformation_ablation(self):
        s=State(.05,0,0,0,(1.,-1.))
        a,r=Model(modulation=0).step(s,1e-4,0)
        b,t=Model().step(s,1e-4,0)
        self.assertEqual(a.deformation,0); self.assertNotEqual(b.deformation,0)
        self.assertEqual(r['mode_force_N'],0)

    def test_thermal_closed(self):
        m=Model(cooling=(0,0)); s=State(.05,0,0,0,(1.,0.))
        a,r=m.step(s,.001,0)
        self.assertAlmostEqual(m.energy(a)+sum(c*(b-t) for c,b,t in zip(m.capacity,a.temperature,s.temperature)),m.energy(s),places=10)
        self.assertAlmostEqual(r['ambient_J'],0,places=10)

    def test_independent_ode_convergence(self):
        from scipy.integrate import solve_ivp
        m=Model(cooling=(0,0),tempco=(0,0)); s=State(.05,.001,0,0,(.1,-.1))
        def rhs(t,y):
            z,x,v,w=y[:4]; i=y[4:]; a,b=m.gradients(z,x,z,x); L=m.matrix(z,x)
            ld=a*v+b*w
            di=np.linalg.solve(L,np.array([1.,0.])-np.asarray(m.resistance)*i-ld*i[::-1])
            return np.r_[v,w,a*i[0]*i[1]/m.reduced_mass,(b*i[0]*i[1]-m.stiffness*x-m.quartic*x**3-m.damping*w)/m.mode_mass,di]
        ref=solve_ivp(rhs,(0,.02),np.r_[s.gap,s.deformation,s.speed,s.mode_speed,s.current],rtol=1e-12,atol=1e-14).y[:,-1]
        errors=[]
        for n in (20,40,80):
            a=s
            for _ in range(n): a,_=m.step(a,.02/n,1)
            errors.append(np.linalg.norm(np.r_[a.gap,a.deformation,a.speed,a.mode_speed,a.current]-ref))
        self.assertTrue(all(3.8<a/b<4.2 for a,b in zip(errors,errors[1:])),errors)

    def test_domains(self):
        with self.assertRaises(ValueError): Model(mutual=.1)
        with self.assertRaises(ValueError): Model().step(State(-1,0,0,0),.01,1)
        with self.assertRaises(ValueError): Model().step(State(.05,0,0,0),0,1)

    def test_schwarzschild(self):
        s=static(EARTH_MU,EARTH_R); g=EARTH_MU/EARTH_R**2
        self.assertAlmostEqual(s['proper_hover_acceleration']-g,s['relativistic_excess'],places=13)
        self.assertAlmostEqual(s['radial_tidal_s2']+2*s['transverse_tidal_s2'],0)
        self.assertGreater(s['proper_hover_acceleration'],g)
        with self.assertRaises(ValueError): static(C*C,2)

    def test_orbits(self):
        self.assertFalse(circular(C*C,5)['radial_stable'])
        self.assertTrue(circular(C*C,7)['radial_stable'])
        self.assertAlmostEqual(circular(C*C,6)['energy_per_rest_energy'],(8/9)**.5)
        with self.assertRaises(ValueError): circular(C*C,3)


class TestSearch2(unittest.TestCase):
    def test_exact_activation_law(self):
        from fractions import Fraction as Q
        from omega.search2 import Observation as O, screen
        train=[O('a','1',1,0,2,2),O('a','2',1,1,5,5),O('a','3',2,1,Q(5,4),Q(5,4))]
        hold=[O('b','1',3,Q(1,2),Q(7,18),Q(7,18))]
        self.assertEqual([n for n in range(1,17) if screen(train,hold,n,10)['robust']],[2])
        self.assertEqual(screen(train,hold,2,10)['training_vertices'],((Q(2),Q(3)),))

    def test_compatibility_not_robust(self):
        from omega.search2 import Observation as O, screen
        train=[O('a','1',1,0,1,3),O('a','2',1,1,4,6)]
        hold=[O('b','1',2,1,1,1)]
        r=screen(train,hold,2,10)
        self.assertTrue(r['compatible']); self.assertFalse(r['robust'])
        self.assertFalse(r['physical_success'])
        self.assertFalse(screen(train,[O('b','2',2,1,3,3)],2,10)['compatible'])

    def test_search_domains(self):
        from omega.search2 import Observation as O, screen
        with self.assertRaises(ValueError): O('a','1',1,.5,0,1)
        train=[O('a','1',1,0,1,3),O('a','2',1,1,4,6)]
        with self.assertRaises(ValueError): screen(train,[O('a','3',2,1,0,1)],2,10)
        self.assertFalse(screen(train,[O('b','3',2,1,0,1)],2,1)['compatible'])
