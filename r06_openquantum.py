"""Finite-dimensional, piecewise-constant GKSL evolution. H in rad/s, jumps in sqrt(1/s).
The reservoir is NOT isolated; this models the spin subsystem, not whole-vehicle momentum.
"""
import numpy as np
from scipy.linalg import expm, eigh
from scipy.constants import hbar,k
import unittest

def hermitian(a):
    a=np.asarray(a,complex)
    if a.ndim!=2 or a.shape[0]!=a.shape[1] or not 1<=len(a)<=16 or not np.isfinite(a).all(): raise ValueError('finite square matrix, dimension 1..16')
    if np.linalg.norm(a-a.conj().T)>1e-12*max(np.linalg.norm(a),1e-300): raise ValueError('non-Hermitian')
    return a

def density(a):
    a=hermitian(a)
    if abs(np.trace(a)-1)>1e-10 or eigh(a,eigvals_only=True)[0]<-1e-10: raise ValueError('invalid density matrix')
    return a

def generator(H,jumps):
    H=hermitian(H); n=len(H); I=np.eye(n)
    L=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for C in jumps:
        C=np.asarray(C,complex)
        if C.shape!=H.shape or not np.isfinite(C).all(): raise ValueError('invalid jump')
        A=C.conj().T@C
        L+=np.kron(C.conj(),C)-.5*(np.kron(I,A)+np.kron(A.T,I))
    if not np.isfinite(L).all(): raise ValueError('generator overflow')
    return L

def evolve(rho,H,jumps,t):
    rho=density(rho); H=hermitian(H)
    if rho.shape!=H.shape or not np.isfinite(t) or t<0: raise ValueError('invalid evolution')
    L=generator(H,jumps); A=t*L
    if not np.isfinite(A).all() or np.linalg.norm(A,1)>1e7: raise ValueError('stiffness outside verified numerical domain')
    out=(expm(A)@rho.ravel(order='F')).reshape(rho.shape,order='F')
    return density(out)

def thermal_jumps(H,T,rate):
    """All-pairs energy-basis transitions with detailed balance; phenomenological bath."""
    H=hermitian(H)
    if not np.isfinite([T,rate]).all() or T<=0 or rate<=0: raise ValueError('invalid bath')
    e,v=eigh(H); jumps=[]
    for i in range(len(e)):
        for j in range(i+1,len(e)):
            op=np.outer(v[:,i],v[:,j].conj()); x=(e[j]-e[i])*hbar/(k*T)
            jumps.extend([np.sqrt(rate)*op,np.sqrt(rate)*np.exp(-x/2)*op.conj().T])
    return jumps

def gibbs(H,T):
    H=hermitian(H)
    if not np.isfinite(T) or T<=0: raise ValueError('invalid temperature')
    e,v=eigh(H); p=np.exp(-(e-e[0])*hbar/(k*T)); p/=p.sum(); return (v*p)@v.conj().T

class Tests(unittest.TestCase):
    def test_unitary(self):
        H=np.array([[0,1],[1,0]]); r=evolve(np.diag([1,0]),H,[],np.pi/2); np.testing.assert_allclose(r,np.diag([0,1]),atol=1e-12)
    def test_amplitude_decay(self):
        r=evolve(np.diag([0,1]),np.zeros((2,2)),[np.array([[0,2],[0,0]])],.25); np.testing.assert_allclose(r,np.diag([1-np.exp(-1),np.exp(-1)]),atol=1e-12)
    def test_dephasing(self):
        r=evolve(np.ones((2,2))/2,np.zeros((2,2)),[np.diag([1,-1])],.5); np.testing.assert_allclose(r,[[.5,.5/np.e],[.5/np.e,.5]])
    def test_thermal_stationary(self):
        H=np.diag([0,1e11,3e11]); g=gibbs(H,2); np.testing.assert_allclose(evolve(g,H,thermal_jumps(H,2,1e10),1e-10),g,atol=1e-12)
    def test_thermal_convergence(self):
        H=np.diag([0,1e8]); g=gibbs(H,.001); np.testing.assert_allclose(evolve(np.diag([1,0]),H,thermal_jumps(H,.001,1e8),1e-6),g,atol=1e-12)
    def test_semigroup(self):
        H=np.array([[1,2j],[-2j,0]]); c=[np.array([[0,1],[0,0]])]; r=np.diag([1,0]); np.testing.assert_allclose(evolve(evolve(r,H,c,.2),H,c,.3),evolve(r,H,c,.5),atol=1e-12)
    def test_trace_preservation(self):
        L=generator(np.diag([0,1]),[np.array([[0,1],[0,0]])]); np.testing.assert_allclose(np.eye(2).ravel(order='F')@L,0,atol=1e-12)
    def test_noncommuting_thermal(self):
        H=np.array([[1,2j],[-2j,0]])*1e9; g=gibbs(H,.1); np.testing.assert_allclose(evolve(g,H,thermal_jumps(H,.1,1e9),1e-8),g,atol=1e-12)
    def test_invalid(self):
        for r in (np.diag([1.2,-.2]),np.eye(2),np.array([[1,1],[0,0]])):
            with self.assertRaises(ValueError): density(r)
        with self.assertRaises(ValueError): evolve(np.diag([1,0]),np.eye(2),[],-1)
    def test_stiffness_guard(self):
        with self.assertRaises(ValueError): evolve(np.diag([1,0]),np.diag([0,1e12]),[],1)
