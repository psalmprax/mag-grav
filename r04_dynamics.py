"""Reduced overdamped phase dynamics; no microscopic or anomalous gravity claim."""
import numpy as np
from scipy.integrate import solve_ivp
from dataclasses import dataclass
import unittest

@dataclass(frozen=True)
class Drive:
    offset: float
    amplitude: float
    omega: float
    def __post_init__(self):
        if not np.all(np.isfinite([self.offset,self.amplitude,self.omega])) or self.omega<0: raise ValueError('invalid drive')
    def value(self,t): return self.offset+self.amplitude*np.sin(self.omega*t)
    def rate(self,t): return self.amplitude*self.omega*np.cos(self.omega*t)

def simulate(A,mobility,drive,q0,duration,height=0,mass=1,beta=0,rtol=1e-9,atol=1e-12):
    """dq/dt=-mobility*dV/dq; external control work and heat sink explicitly logged.
    Fixed height, prescribed drive; not an isolated propulsion model. Exact endpoints
    are absorbing in this deterministic model; no thermal nucleation is included.
    """
    vals=[A,mobility,q0,duration,height,mass,beta,rtol,atol]
    if not np.all(np.isfinite(vals)) or min(A,mobility,duration,mass,rtol,atol)<=0 or not 0<=q0<=1 or not 0<=beta<=1: raise ValueError('invalid parameters')
    g=9.81; h0=mass*g*height*beta
    def s(q): return q*q*(3-2*q)
    def potential(q,t): return A*q*q*(1-q)**2-(drive.value(t)+h0)*s(q)
    def rhs(t,y):
        q=y[0]; grad=2*A*q*(1-q)*(1-2*q)-(drive.value(t)+h0)*6*q*(1-q)
        return [-mobility*grad,-drive.rate(t)*s(q),mobility*grad*grad]
    max_step=min(duration/100, 0.1/drive.omega if drive.omega else duration)
    sol=solve_ivp(rhs,(0,duration),[q0,0,0],rtol=rtol,atol=atol,max_step=max_step,method='DOP853')
    if not sol.success or not np.all(np.isfinite(sol.y)) or np.min(sol.y[0]) < -10*atol or np.max(sol.y[0])>1+10*atol: raise RuntimeError('invalid integration')
    q,w,heat=sol.y[:,-1]; delta=potential(q,duration)-potential(q0,0)
    return dict(q=float(q),work_J=float(w),heat_J=float(heat),delta_V_J=float(delta),residual_J=float(delta-w+heat),steps=len(sol.t),q_min=float(min(sol.y[0])),q_max=float(max(sol.y[0])))

class Tests(unittest.TestCase):
    def test_constant_downhill(self):
        r=simulate(1,1,Drive(1,0,0),.2,5)
        self.assertGreater(r['q'],.99); self.assertGreater(r['heat_J'],0); self.assertAlmostEqual(r['work_J'],0); self.assertLess(abs(r['residual_J']),1e-8)
    def test_periodic_balance(self):
        r=simulate(1,1,Drive(0,2,2),.4,8)
        self.assertLess(abs(r['residual_J']),1e-8); self.assertGreaterEqual(r['heat_J'],0)
    def test_bounds_and_endpoints(self):
        for q in (0,1): self.assertAlmostEqual(simulate(1,1,Drive(0,2,2),q,3)['q'],q)
    def test_null_height(self):
        a=simulate(1,1,Drive(0,2,2),.4,2); b=simulate(1,1,Drive(0,2,2),.4,2,height=5)
        self.assertAlmostEqual(a['q'],b['q']); self.assertAlmostEqual(a['delta_V_J'],b['delta_V_J'])
    def test_convergence(self):
        a=simulate(1,1,Drive(.1,2,2),.4,8,rtol=1e-7,atol=1e-10); b=simulate(1,1,Drive(.1,2,2),.4,8,rtol=1e-11,atol=1e-14)
        self.assertLess(abs(a['q']-b['q']),1e-7)
    def test_invalid(self):
        with self.assertRaises(ValueError): simulate(1,-1,Drive(1,0,0),.5,1)
