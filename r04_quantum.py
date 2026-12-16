"""Finite spin-1/2 chain: exact diagonalization, not a microscopic Fe3O4 or NV model.
Hamiltonian in joules: -J sum ZZ - Gamma sum X - mu B sum Z.
"""
import numpy as np
from scipy.linalg import eigh
import unittest

Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]]); I=np.eye(2)

def operator(n,items):
    out=np.ones((1,1))
    for i in range(n): out=np.kron(out,items.get(i,I))
    return out

def ground(n,J,Gamma,mu,B,gradient):
    if not isinstance(n,int) or not 1<=n<=8 or not np.all(np.isfinite([J,Gamma,mu,B,gradient])) or mu<0: raise ValueError('invalid spin model')
    M=sum(operator(n,{i:Z}) for i in range(n))*mu
    H=-B*M-Gamma*sum(operator(n,{i:X}) for i in range(n))-J*sum((operator(n,{i:Z,i+1:Z}) for i in range(n-1)),np.zeros_like(M))
    scale=np.max(np.abs(H))
    if scale==0: raise ValueError('degenerate ground state')
    es,vs=eigh(H/scale,subset_by_index=[0,1]); gap=(es[1]-es[0])*scale
    if es[1]-es[0] <= 1e-10: raise ValueError('ground state degenerate or unresolved')
    v=vs[:,0]; moment=float(v@M@v); force=moment*gradient
    return {'energy_J':float(es[0]*scale),'gap_J':float(gap),'moment_Am2':moment,'sample_force_N':force,'source_force_N':-force,'net_pair_force_N':0.}

class Tests(unittest.TestCase):
    def test_one_spin(self):
        r=ground(1,0,3,2,2,7); self.assertAlmostEqual(r['energy_J'],-5); self.assertAlmostEqual(r['moment_Am2'],1.6); self.assertAlmostEqual(r['sample_force_N'],11.2)
    def test_force_derivative(self):
        B=1.; d=1e-5; grad=4.; a=ground(3,.8,.5,.7,B,grad); b=ground(3,.8,.5,.7,B+d,grad); c=ground(3,.8,.5,.7,B-d,grad)
        self.assertAlmostEqual(a['sample_force_N'],-grad*(b['energy_J']-c['energy_J'])/(2*d),places=7)
    def test_reversal(self):
        a=ground(3,.8,.5,.7,1,4); b=ground(3,.8,.5,.7,-1,4); self.assertAlmostEqual(a['moment_Am2'],-b['moment_Am2']); self.assertEqual(a['sample_force_N']+a['source_force_N'],0)
    def test_scaling(self):
        for n in (1,2,4): self.assertAlmostEqual(ground(n,0,1,2,3,1)['moment_Am2'],n*ground(1,0,1,2,3,1)['moment_Am2'])
    def test_degenerate(self):
        with self.assertRaises(ValueError): ground(2,1,0,1,0,1)
    def test_small_units(self):
        a=ground(2,1,.5,.7,1,4); b=ground(2,1e-23,.5e-23,.7e-23,1,4); self.assertAlmostEqual(a['moment_Am2'],b['moment_Am2']/1e-23)
