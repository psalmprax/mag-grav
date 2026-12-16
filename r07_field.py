"""Translation-invariant reduced scalar-field toy model (dimensionless).
Periodic Fourier sine/cosine pair, movable body x, internal activation q.
No identification with gravity, no relativistic spacetime solver. Field included
in energy/momentum ledger; translation symmetry gives exact Noether charge.
"""
import numpy as np
from scipy.integrate import solve_ivp
import unittest

def simulate(initial=(0.,0.,.5,0.,0.,0.,0.,0.), mass=2., omega=1.5, wave=1., coupling=.6, stiffness=2., duration=20., rtol=1e-10):
    # x, p, q, pq, a, pa, b, pb; Vint=g*q*(a cos(kx)+b sin(kx))
    y=np.asarray(initial,float)
    if y.shape!=(8,) or not np.isfinite(y).all() or not np.isfinite([mass,omega,wave,coupling,stiffness,duration,rtol]).all() or min(mass,omega,wave,stiffness,duration,rtol)<=0 or coupling**2>=stiffness*omega**2: raise ValueError('invalid parameters or unstable quadratic potential')
    def rhs(t,y):
        x,p,q,pq,a,pa,b,pb=y; C=np.cos(wave*x); S=np.sin(wave*x)
        return [p/mass,coupling*q*wave*(a*S-b*C),pq,-stiffness*q-coupling*(a*C+b*S),pa,-omega**2*a-coupling*q*C,pb,-omega**2*b-coupling*q*S]
    sol=solve_ivp(rhs,(0,duration),y,method='DOP853',rtol=rtol,atol=rtol*.01,t_eval=np.linspace(0,duration,401))
    if not sol.success: raise RuntimeError(sol.message)
    x,p,q,pq,a,pa,b,pb=sol.y
    E=p*p/(2*mass)+pq*pq/2+stiffness*q*q/2+(pa*pa+pb*pb+omega**2*(a*a+b*b))/2+coupling*q*(a*np.cos(wave*x)+b*np.sin(wave*x))
    pf=wave*(a*pb-b*pa); P=p+pf
    return {'time':sol.t,'body_x':x,'body_p':p,'field_p':pf,'total_p':P,'energy':E,'momentum_error':float(np.max(abs(P-P[0]))),'energy_error':float(np.max(abs(E-E[0])))}

class Tests(unittest.TestCase):
    def test_recoil(self):
        r=simulate(initial=(0,0,.5,0,0,0,.4,0)); self.assertGreater(np.max(abs(r['body_p'])),.01); self.assertLess(r['momentum_error'],1e-8); self.assertLess(r['energy_error'],1e-8)
    def test_null(self):
        r=simulate(); np.testing.assert_allclose(r['body_p'],0,atol=1e-14)
    def test_decoupled(self):
        r=simulate(initial=(0,.7,.5,0,0,0,.4,0),coupling=0); np.testing.assert_allclose(r['body_x'],.35*r['time'],atol=1e-10)
    def test_symmetry(self):
        d=.7; a=simulate(initial=(0,0,.5,0,0,0,.4,0)); b=simulate(initial=(d,0,.5,0,-.4*np.sin(d),0,.4*np.cos(d),0)); np.testing.assert_allclose(a['body_p'],b['body_p'],atol=1e-9)
    def test_stability(self):
        with self.assertRaises(ValueError): simulate(coupling=3)
    def test_refinement(self):
        initial=(0,0,.5,0,0,0,.4,0); a=simulate(initial,rtol=1e-7); b=simulate(initial); np.testing.assert_allclose(a['body_x'],b['body_x'],atol=1e-6)
