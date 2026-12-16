"""Necessary algebraic screen for a single classical vacuum Maxwell field.
Local orthonormal coordinates (-,+,+,+); passing is not source construction.
"""
import numpy as np
import unittest
from r08_geometry import em_tensor
ETA=np.diag([-1.,1.,1.,1.])

def screen(T,tol=1e-9):
    a=np.asarray(T,float)
    if a.shape!=(4,4) or not np.isfinite(a).all() or not 0<tol<1e-2: raise ValueError('invalid tensor/tolerance')
    scale=float(np.max(np.abs(a)))
    if scale==0: return dict(status='not_excluded',scale=0.,failures=[],trace=0.,square_error=0.,flux_margin=0.)
    a=a/scale
    m=ETA@a; m2=m@m; k=np.trace(m2)/4
    err=float(np.max(np.abs(m2-k*np.eye(4)))); tr=float(np.trace(m)); margin=float(a[0,0]-np.linalg.norm(a[0,1:]))
    failures=[]
    if np.max(np.abs(a-a.T))>tol: failures.append('symmetry')
    if abs(tr)>tol: failures.append('trace')
    if err>tol or k < -tol: failures.append('Rainich_square')
    if margin < -tol: failures.append('causal_energy_flux')
    return dict(status='excluded' if failures else 'not_excluded',scale=scale,failures=failures,trace=tr,square_error=err,flux_margin=margin)

class Tests(unittest.TestCase):
    def test_random(self):
        rng=np.random.default_rng(42)
        for e,b in zip(rng.normal(size=(100,3))*1e8,rng.normal(size=(100,3))): self.assertEqual(screen(em_tensor(e,b))['status'],'not_excluded')
    def test_null(self):
        from scipy.constants import c
        self.assertEqual(screen(em_tensor([c,0,0],[0,1,0]))['status'],'not_excluded')
    def test_dust(self): self.assertIn('trace',screen(np.diag([1,0,0,0]))['failures'])
    def test_radiation_fluid(self): self.assertIn('Rainich_square',screen(np.diag([3,1,1,1]))['failures'])
    def test_negative(self): self.assertIn('causal_energy_flux',screen(-em_tensor([0,0,0],[0,1,0]))['failures'])
    def test_scale(self):
        t=em_tensor([0,0,0],[0,1,0]); self.assertEqual(screen(t*1e-200)['status'],'not_excluded'); self.assertEqual(screen(t*1e200)['status'],'not_excluded')
    def test_zero(self): self.assertEqual(screen(np.zeros((4,4)))['status'],'not_excluded')
    def test_nonsymmetric(self):
        a=np.zeros((4,4)); a[0,1]=1; self.assertIn('symmetry',screen(a)['failures'])
    def test_invalid(self):
        with self.assertRaises(ValueError): screen(np.zeros((3,3)))
