"""Finite mixed-spin Heisenberg clusters and canonical thermal observables.
Illustrative ferrimagnetic clusters, not calibrated Fe3O4. Energies in joules.
Supports arbitrary small spin S per site, arbitrary exchange graph, uniform field.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.constants import k
from scipy.sparse import csr_matrix,eye,kron
from scipy.sparse.linalg import eigsh
import unittest

def spin(s):
    if not np.isfinite(s) or s<.5 or s>3 or 2*s!=round(2*s): raise ValueError('spin must be 1/2,1,...,3')
    m=np.arange(s,-s-1,-1); p=np.zeros((len(m),len(m)))
    for i in range(1,len(m)): p[i-1,i]=np.sqrt(s*(s+1)-m[i]*(m[i]+1))
    return (csr_matrix((p+p.T)/2),csr_matrix((p-p.T)/(2j)),csr_matrix(np.diag(m)))

def model(spins,edges,moments,B,max_dim=65536):
    spins=tuple(spins); moments=np.asarray(moments,float); n=len(spins)
    if not n or moments.shape!=(n,) or not np.all(np.isfinite(moments)) or not np.isfinite(B): raise ValueError('invalid model')
    ops=[spin(s) for s in spins]; dims=[a[0].shape[0] for a in ops]; dim=int(np.prod(dims,dtype=object))
    if dim>max_dim: raise ValueError('basis exceeds configured cap')
    def embed(items):
        a=csr_matrix([[1.]])
        for i,d in enumerate(dims): a=kron(a,items.get(i,eye(d,format='csr')),format='csr')
        return a
    M=csr_matrix((dim,dim),dtype=complex); H=M.copy(); seen=set()
    for i,mu in enumerate(moments): M+=mu*embed({i:ops[i][2]})
    for i,j,J in edges:
        if not isinstance(i,int) or not isinstance(j,int) or not 0<=i<n or not 0<=j<n or i==j or not np.isfinite(J) or tuple(sorted((i,j))) in seen: raise ValueError('invalid or duplicate edge')
        seen.add(tuple(sorted((i,j))))
        for a,b in zip(ops[i],ops[j]): H+=J*embed({i:a,j:b})
    H-=B*M
    # The y*y term is real in the chosen Sz basis; use real symmetric solver.
    return H.real.tocsr(),M.real.tocsr()

def equilibrium(H,M,T,max_dim=1024):
    if not np.isfinite(T) or T<=0 or H.shape!=M.shape or H.shape[0]>max_dim: raise ValueError('invalid or oversized thermal model')
    a=H.toarray(); b=M.toarray()
    if not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)): raise ValueError('nonfinite model')
    scale=max(np.max(np.abs(a)),k*T); e,v=eigh(a/scale); e*=scale
    p=np.exp(-(e-e[0])/(k*T)); Z=p.sum(); p/=Z
    m=np.einsum('ij,ij->j',v,b@v); U=float(p@e); F=float(e[0]-k*T*np.log(Z)); var=float(p@((e-U)**2))
    return {'internal_energy_J':U,'free_energy_J':F,'moment_Am2':float(p@m),'heat_capacity_J_K':var/(k*T*T),'entropy_J_K':(U-F)/T,'dimension':len(e)}

def sparse_ground(H,tol=1e-10):
    if H.shape[0]<3 or not 0<tol<1 or not np.all(np.isfinite(H.data)): raise ValueError('invalid sparse eigensystem')
    if H.shape[0]!=H.shape[1] or np.iscomplexobj(H.data): raise ValueError('real square sparse matrix required')
    delta=H-H.T
    if delta.nnz and max(abs(delta.data))>0: raise ValueError('symmetric sparse matrix required')
    scale=max(abs(H.data),default=0)
    if scale==0: raise ValueError('zero Hamiltonian has no unique ground state')
    a=H/scale; v0=np.random.default_rng(42).normal(size=H.shape[0]); e,v=eigsh(a,k=2,which='SA',v0=v0,tol=tol); order=np.argsort(e); e=e[order]; v=v[:,order]; residual=float(np.max(np.linalg.norm(a@v-v*e,axis=0)))
    if residual>max(1e-8,100*tol): raise RuntimeError('eigenpair residual exceeds threshold')
    return {'energy_J':float(e[0]*scale),'gap_J':float((e[1]-e[0])*scale),'relative_residual':residual,'dimension':H.shape[0],'unique_resolved':False,'ritz_gap_resolved':bool(e[1]-e[0]>max(1e-8,10*residual))}

class Tests(unittest.TestCase):
    def test_singlet_triplet(self):
        H,M=model([.5,.5],[(0,1,1)],[1,1],0); np.testing.assert_allclose(np.linalg.eigvalsh(H.toarray()),[-.75,.25,.25,.25],atol=1e-14)
    def test_mixed_spin(self):
        H,M=model([1,.5],[(0,1,1)],[1,1],0); np.testing.assert_allclose(np.linalg.eigvalsh(H.toarray()),[-1,-1,.5,.5,.5,.5],atol=1e-14)
    def test_thermal_single(self):
        T=3; mu=k*T; H,M=model([.5],[],[mu],2); r=equilibrium(H,M,T); np.testing.assert_allclose(r['moment_Am2'],mu/2*np.tanh(1),rtol=1e-12); self.assertGreater(r['heat_capacity_J_K'],0)
    def test_thermal_high(self):
        H,M=model([1,.5],[(0,1,k)],[k,k],0); r=equilibrium(H,M,1e6); np.testing.assert_allclose(r['entropy_J_K']/k,np.log(6),rtol=1e-10)
    def test_free_energy(self):
        def r(B): return equilibrium(*model([1,.5],[(0,1,k)],[k,2*k],B),2)
        d=1e-5; np.testing.assert_allclose(r(.4)['moment_Am2'],-(r(.4+d)['free_energy_J']-r(.4-d)['free_energy_J'])/(2*d),rtol=1e-8)
    def test_sparse_dense(self):
        H,M=model([.5]*6,[(i,i+1,1e-23) for i in range(5)],[1e-23]*6,.1); r=sparse_ground(H); np.testing.assert_allclose(r['energy_J'],np.linalg.eigvalsh(H.toarray())[0],rtol=1e-9)
    def test_sparse_not_uniqueness_certificate(self):
        H,M=model([.5]*4,[(i,i+1,1e-23) for i in range(3)],[1e-23]*4,.1)
        self.assertFalse(sparse_ground(H)['unique_resolved'])
    def test_sparse_invalid_symmetry(self):
        with self.assertRaises(ValueError): sparse_ground(csr_matrix([[1.,2.,0.],[0.,1.,0.],[0.,0.,1.]]))
    def test_invalid(self):
        with self.assertRaises(ValueError): model([.5,.5],[(0,1,1),(1,0,1)],[1,1],0)
        with self.assertRaises(ValueError): model([.5]*10,[],[1]*10,0,max_dim=100)
