import unittest
import numpy as np
from edfi.dmce import Model, example


class TestDMCE(unittest.TestCase):
    def test_decoupled(self):
        m=example(0,0); w=900.; r=m.harmonic(w,[1,0,0])
        self.assertAlmostEqual(r.coordinate[0],1/(1e4-.01*w*w+1j*w))
        self.assertEqual(r.coordinate[1],0)
        self.assertEqual(r.coordinate[2],0)

    def test_coupled_transfer(self):
        m=example(); r=m.harmonic(1000,[1,0,0])
        self.assertGreater(abs(r.coordinate[1]),0)
        self.assertGreater(r.losses[2],0)
        self.assertAlmostEqual(r.input_power,sum(r.losses))

    def test_cycle_average(self):
        m=example(); w=1200.; f=np.array([1+2j,3j,.2]); r=m.harmonic(w,f)
        phase=np.exp(2j*np.pi*np.arange(2048)/2048)
        v=(r.velocity[:,None]*phase).real
        q=(r.coordinate[:,None]*phase).real
        self.assertAlmostEqual(np.mean(np.sum((f[:,None]*phase).real*v,axis=0)),r.input_power)
        self.assertAlmostEqual(np.mean(np.sum(v*(m.M@v)+q*(m.K@q),axis=0))/2,r.stored_energy)
        self.assertLess(np.max(abs(np.sum(v*(m.G@v),axis=0))),1e-12)

    def test_scaling(self):
        a=example().harmonic(1000,[1,0,0]); b=example().harmonic(1000,[2j,0,0])
        np.testing.assert_allclose(b.coordinate,2j*a.coordinate)
        self.assertAlmostEqual(b.input_power,4*a.input_power)

    def test_midpoint_ledger(self):
        m=example(); q=np.zeros(3); v=q.copy(); work=heat=0.
        for n in range(2000):
            q,v,w,h=m.step(q,v,1e-5,[np.cos(1000*(n+.5)*1e-5),0,0]); work+=w; heat+=h
        self.assertAlmostEqual(m.energy(q,v),work-heat,places=12)
        e=m.energy(q,v)
        for n in range(100):
            q,v,_,_=m.step(q,v,1e-5,[0,0,0]); self.assertLessEqual(m.energy(q,v),e+1e-15); e=m.energy(q,v)

    def test_midpoint_convergence(self):
        m=example(); out=[]
        for n in (100,200,400):
            q=np.zeros(3); v=q.copy()
            for i in range(n): q,v,_,_=m.step(q,v,.01/n,[1,0,0])
            out.append(np.r_[q,v])
        ratio=np.linalg.norm(out[0]-out[1])/np.linalg.norm(out[1]-out[2])
        self.assertTrue(3.8<ratio<4.2)

    def test_invalid(self):
        for a,b in [(float('nan'),0),(1,2e5)]:
            with self.assertRaises(ValueError): example(a,b)
        with self.assertRaises(ValueError): example().harmonic(0,[1,0,0])
        with self.assertRaises(ValueError): example().step([0]*3,[0]*3,-1,[0]*3)
        with self.assertRaises(ValueError): example().energy([1j,0,0],[0]*3)

    def test_passivity_grid(self):
        for w in np.geomspace(10,10000,100):
            r=example().harmonic(w,[1,0,0]); self.assertGreater(r.input_power,0)
            self.assertLess(abs(r.residual),1e-12)
            self.assertGreaterEqual(r.stored_energy,0)
