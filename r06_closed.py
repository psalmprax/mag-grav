"""Conservative reduced mechanical model with an internal actuator coordinate.
Not a relativistic field model. No external force in this benchmark.
V = k/2*(x2-x1-l0-a*q)^2 + b/4*(q^2-1)^2.
The internal coordinate q is a modeled generalized coordinate, not physical mass reduction.
"""
import numpy as np
from scipy.integrate import solve_ivp
import unittest

def simulate(m1=2.,m2=3.,I=1.,k=4.,a=.5,b=1.,l0=1.,initial=(0,1.3,0,.2,-.1,1),duration=20.,tol=1e-10):
    y=np.asarray(initial,float)
    if y.shape!=(6,) or not np.isfinite(y).all() or not np.isfinite([m1,m2,I,k,a,b,l0,duration,tol]).all() or min(m1,m2,I,k,b,duration,tol)<=0 or not 1e-13<=tol<=1e-3: raise ValueError('invalid model')
    def rhs(t,y):
        x1,x2,q,v1,v2,w=y; s=k*(x2-x1-l0-a*q)
        return [v1,v2,w,s/m1,-s/m2,(a*s-b*q*(q*q-1))/I]
    sol=solve_ivp(rhs,(0,duration),y,method='DOP853',rtol=tol,atol=tol*.01,t_eval=np.linspace(0,duration,501))
    if not sol.success or not np.isfinite(sol.y).all(): raise RuntimeError('integration failed')
    x1,x2,q,v1,v2,w=sol.y; E=.5*(m1*v1*v1+m2*v2*v2+I*w*w+k*(x2-x1-l0-a*q)**2)+b/4*(q*q-1)**2
    P=m1*v1+m2*v2; X=(m1*x1+m2*x2)/(m1+m2)
    return {'energy_initial_J':float(E[0]),'energy_drift_J':float(max(abs(E-E[0]))),'momentum_drift_kg_m_s':float(max(abs(P-P[0]))),'com_error_m':float(max(abs(X-X[0]-P[0]*sol.t/(m1+m2)))),'body1_displacement_m':float(x1[-1]-x1[0]),'body2_displacement_m':float(x2[-1]-x2[0]),'internal_range':float(np.ptp(q))}

class Tests(unittest.TestCase):
    def test_internal_motion(self):
        r=simulate(); self.assertGreater(r['internal_range'],.1); self.assertLess(r['energy_drift_J'],1e-8); self.assertLess(r['momentum_drift_kg_m_s'],1e-12); self.assertLess(r['com_error_m'],1e-12)
    def test_zero_initial_momentum(self):
        r=simulate(initial=(0,1.3,0,0,0,1)); self.assertLess(r['com_error_m'],1e-12); self.assertAlmostEqual(2*r['body1_displacement_m']+3*r['body2_displacement_m'],0,places=11)
    def test_convergence(self):
        r1=simulate(tol=1e-6); r2=simulate(tol=1e-10); self.assertLess(r2['energy_drift_J'],r1['energy_drift_J'])
    def test_translation(self):
        r=simulate(); s=simulate(initial=(10,11.3,0,.2,-.1,1)); np.testing.assert_allclose(r['body1_displacement_m'],s['body1_displacement_m'],atol=1e-8)
    def test_invalid(self):
        with self.assertRaises(ValueError): simulate(m1=0)
