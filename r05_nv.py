"""NV electronic ground triplet, SI force. No optical kinetics or anomalous gravity.
H/h in Hz. gamma positive in H=+h*gamma*B.S; moment = -dH/dB.
Pumped state is an idealized m_s=0 preparation followed by complete energy dephasing,
not a model of steady-state optical polarization in the OIST experiment.
"""
import numpy as np
from scipy.constants import h,k
from scipy.linalg import eigh
import unittest
D=2.87e9; GAMMA=28e9
SZ=np.diag([1.,0.,-1.]); SX=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2); SY=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2)
S=np.array([SX,SY,SZ],complex)
AXES=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)

def vector(x):
    a=np.asarray(x,float)
    if a.shape!=(3,) or not np.all(np.isfinite(a)): raise ValueError('finite 3-vector required')
    return a

def state(B,axis,T=300.,mode='thermal',D_hz=D,gamma=GAMMA):
    B,axis=vector(B),vector(axis)
    if not np.isclose(np.linalg.norm(axis),1,rtol=0,atol=1e-12) or not np.all(np.isfinite([T,D_hz,gamma])) or T<=0 or D_hz<=0 or gamma<=0: raise ValueError('invalid parameters')
    Sn=np.einsum('i,ijk->jk',axis,S); Sn2=Sn@Sn
    H=D_hz*Sn2+gamma*np.einsum('i,ijk->jk',B,S)
    e,v=eigh(H); p0=np.eye(3)-Sn2
    if mode=='thermal':
        p=np.exp(-(e-e[0])*h/(k*T)); p/=p.sum(); rho=(v*p)@v.conj().T
    elif mode=='dephased_m0':
        # Degenerate spectral subspaces retain their coherences, making the result basis-invariant.
        rho=np.zeros((3,3),complex); start=0
        for stop in range(1,4):
            if stop==3 or e[stop]-e[start]>max(1.,np.max(np.abs(e)))*1e-12:
                P=v[:,start:stop]@v[:,start:stop].conj().T; rho+=P@p0@P; start=stop
    else: raise ValueError('unknown state')
    moment=-h*gamma*np.array([np.trace(rho@op).real for op in S]); return e,rho,moment

def ensemble(B,gradient,counts,T=300.,mode='thermal'):
    """gradient[i,j] = dB_j/dx_i (T/m), counts for four <111> axes."""
    B=vector(B); G=np.asarray(gradient,float); n=np.asarray(counts,float)
    if G.shape!=(3,3) or n.shape!=(4,) or not np.all(np.isfinite(G)) or not np.all(np.isfinite(n)) or np.any(n<0): raise ValueError('invalid ensemble')
    m=sum((ni*state(B,a,T,mode)[2] for a,ni in zip(AXES,n)),np.zeros(3)); F=G@m
    if not np.all(np.isfinite(F)): raise ValueError('overflow')
    return F

class Tests(unittest.TestCase):
    def test_spin_algebra(self): np.testing.assert_allclose(SX@SY-SY@SX,1j*SZ,atol=1e-15)
    def test_zero_field(self):
        e,r,m=state([0,0,0],[0,0,1]); np.testing.assert_allclose(e,[0,D,D],atol=1e-6); np.testing.assert_allclose(m,0,atol=1e-36)
    def test_axial_zeeman(self):
        B=.01; e,_,_=state([0,0,B],[0,0,1]); np.testing.assert_allclose(e,[0,D-GAMMA*B,D+GAMMA*B])
    def test_thermal_state(self):
        for mode in ('thermal','dephased_m0'):
            _,r,_=state([.01,.02,.03],AXES[0],mode=mode); self.assertAlmostEqual(np.trace(r).real,1); self.assertGreaterEqual(np.linalg.eigvalsh(r).min(),-1e-14)
    def test_free_energy_derivative(self):
        B=.03; d=1e-6; T=2
        def f(b):
            e=state([b,0,0],AXES[0],T)[0]*h; return e[0]-k*T*np.log(np.exp(-(e-e[0])/(k*T)).sum())
        m=state([B,0,0],AXES[0],T)[2][0]; np.testing.assert_allclose(m,-(f(B+d)-f(B-d))/(2*d),rtol=1e-7,atol=1e-32)
    def test_gradient(self):
        G=np.diag([1,1,-2]); B=[.01,.02,.03]; n=[1e9]*4
        a=ensemble(B,G,n); np.testing.assert_allclose(ensemble(B,-G,n),-a,atol=1e-28); np.testing.assert_array_equal(ensemble(B,0*G,n),0)
    def test_moment_bound(self):
        for mode in ('thermal','dephased_m0'):
            _,_,m=state([.1,.2,.3],AXES[1],mode=mode); self.assertLessEqual(np.linalg.norm(m),h*GAMMA*(1+1e-12))
    def test_degenerate_preparation(self):
        _,r,m=state([0,0,0],AXES[0],mode='dephased_m0'); np.testing.assert_allclose(np.linalg.eigvalsh(r),[0,0,1],atol=1e-12); np.testing.assert_allclose(m,0,atol=1e-35)
    def test_invalid(self):
        with self.assertRaises(ValueError): state([0,0,0],[0,0,2])
        with self.assertRaises(ValueError): ensemble([0,0,0],np.eye(3),[1,-1,1,1])
