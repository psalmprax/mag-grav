"""Illustrative single minority electron, three B sites, two orbitals/site.
All energies meV, time ps, distortion dimensionless. Frozen aligned core spins;
not a calibrated crystal or a bulk Verwey transition. The two distortions can
modulate site splitting and hopping. No gravitational interaction is assumed.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.constants import hbar, electron_volt, k
import unittest
HBAR=hbar/(electron_volt*1e-3)*1e12
KB=k/(electron_volt*1e-3)

def operators(t=12., split=5., hopping_coupling=4., orbital_coupling=8.):
    if not np.isfinite([t,split,hopping_coupling,orbital_coupling]).all(): raise ValueError('nonfinite parameters')
    H=np.diag([0.,split,0.,split,0.,split]); A=np.zeros((6,6)); B=A.copy()
    for i,j in [(0,1),(1,2)]:
        for orb in (0,1):
            a,b=2*i+orb,2*j+orb
            H[a,b]=H[b,a]=-t*(1 if orb==0 else .5)
            A[a,b]=A[b,a]=-hopping_coupling*(1 if orb==0 else .5)
    B[2,2]=-orbital_coupling; B[3,3]=orbital_coupling
    return H,np.array([A,B])

def thermal(q,T,ops=None):
    H,D=operators() if ops is None else ops; q=np.asarray(q,float)
    if q.shape!=(2,) or not np.isfinite(q).all() or not np.isfinite(T) or T<=0: raise ValueError('invalid state')
    H=H+np.einsum('i,ijk->jk',q,D); e,v=eigh(H); p=np.exp(-(e-e[0])/(KB*T)); Z=p.sum(); p/=Z
    rho=(v*p)@v.T
    return {'free_meV':float(e[0]-KB*T*np.log(Z)), 'charge':np.diag(rho).reshape(3,2).sum(1), 'orbital':np.diag(rho).reshape(3,2).sum(0), 'force_meV':-np.einsum('ij,kji->k',rho,D), 'rho':rho}

def trajectory(q0,v0,psi0,duration=2.,stiffness=20.,inertia=10.,ops=None,rtol=1e-10):
    H,D=operators() if ops is None else ops; q0=np.asarray(q0,float); v0=np.asarray(v0,float); psi0=np.asarray(psi0,complex)
    if q0.shape!=(2,) or v0.shape!=(2,) or psi0.shape!=(6,) or not np.isfinite(np.r_[q0,v0,psi0]).all() or abs(np.linalg.norm(psi0)-1)>1e-10 or not np.isfinite([duration,stiffness,inertia,rtol]).all() or min(duration,stiffness,inertia,rtol)<=0: raise ValueError('invalid initial state')
    def rhs(t,y):
        q=y[:2].real; v=y[2:4].real; psi=y[4:]; h=H+np.einsum('i,ijk->jk',q,D)
        force=-np.array([np.vdot(psi,d@psi).real for d in D])-stiffness*q
        return np.r_[v,force/inertia,-1j*h@psi/HBAR]
    sol=solve_ivp(rhs,(0,duration),np.r_[q0,v0,psi0],rtol=rtol,atol=rtol*.01,method='DOP853',t_eval=np.linspace(0,duration,101))
    if not sol.success: raise RuntimeError(sol.message)
    q=sol.y[:2].real.T; v=sol.y[2:4].real.T; p=sol.y[4:].T
    energy=np.array([np.vdot(w,(H+np.einsum('i,ijk->jk',x,D))@w).real+stiffness*(x@x)/2+inertia*(u@u)/2 for x,u,w in zip(q,v,p)])
    return {'time_ps':sol.t,'q':q,'charge':abs(p.reshape(-1,3,2))**2,'energy_meV':energy,'norm_error':float(np.max(abs(np.sum(abs(p)**2,axis=1)-1))), 'energy_error_meV':float(np.max(abs(energy-energy[0])))}

class Tests(unittest.TestCase):
    def test_symmetry(self):
        H,D=operators(); self.assertTrue(np.allclose(H,H.T)); self.assertTrue(np.allclose(D,D.transpose(0,2,1)))
    def test_charge(self):
        r=thermal([.1,.2],125); self.assertAlmostEqual(r['charge'].sum(),1); self.assertAlmostEqual(r['orbital'].sum(),1); self.assertAlmostEqual(r['charge'][0],r['charge'][2])
    def test_force(self):
        q=np.array([.2,.3]); d=1e-5; f=thermal(q,125)['force_meV']; numerical=[]
        for e in np.eye(2): numerical.append(-(thermal(q+d*e,125)['free_meV']-thermal(q-d*e,125)['free_meV'])/(2*d))
        np.testing.assert_allclose(f,numerical,rtol=1e-7,atol=1e-7)
    def test_uncoupled_spectrum(self):
        H,D=operators(12,5,0,0); np.testing.assert_allclose(np.linalg.eigvalsh(H),np.sort([-12*np.sqrt(2),0,12*np.sqrt(2),5-6*np.sqrt(2),5,5+6*np.sqrt(2)]),atol=1e-12)
    def test_high_temperature(self): np.testing.assert_allclose(thermal([0,0],1e9)['charge'],np.ones(3)/3,atol=1e-7)
    def test_dynamics(self):
        r=trajectory([.1,.2],[0,0],[0,0,1,0,0,0]); self.assertLess(r['norm_error'],1e-7); self.assertLess(r['energy_error_meV'],1e-6)
    def test_refinement(self):
        a=trajectory([.1,.2],[0,0],[0,0,1,0,0,0],rtol=1e-7); b=trajectory([.1,.2],[0,0],[0,0,1,0,0,0],rtol=1e-10); np.testing.assert_allclose(a['q'],b['q'],atol=1e-6)
    def test_invalid(self):
        with self.assertRaises(ValueError): thermal([0,0],0)
        with self.assertRaises(ValueError): trajectory([0,0],[0,0],np.zeros(6))
