"""Seven-state incoherent NV optical-cycle model: g0,g+,g-,e0,e+,e-,s.
Rates in inverse microseconds. Radiative/ISC rate scales based on MacQuarrie et al. (2017),
Table 1; symmetric singlet branching is explicit and adjustable. Not a fit to OIST data.
"""
import numpy as np
from scipy.linalg import expm
from scipy.constants import h,k
from r05_nv import D,GAMMA
import unittest

def rate_matrix(pump,rad=(64.9,65.3),isc=(10.6,79.8),singlet=(3.,2.61),mix=0.,T=300.,B=0.):
    vals=np.asarray([pump,*rad,*isc,*singlet,mix,T,B],float)
    if not np.isfinite(vals).all() or np.any(vals[:-2]<0) or T<=0: raise ValueError('invalid rates')
    Q=np.zeros((7,7)); E=h*np.array([0,D+GAMMA*B,D-GAMMA*B]);
    def add(a,b,r): Q[b,a]+=r; Q[a,a]-=r
    for i in range(3):
        j=int(i!=0); add(i,i+3,pump); add(i+3,i,rad[j]); add(i+3,6,isc[j]); add(6,i,singlet[j])
    for i in range(3):
        for j in range(i+1,3):
            d=(E[j]-E[i])/(k*T); add(i,j,mix*np.exp(-max(d,0))); add(j,i,mix*np.exp(-max(-d,0)))
    if not np.isfinite(Q).all(): raise ValueError('overflow')
    return Q

def propagate(p,Q,t):
    p=np.asarray(p,float); Q=np.asarray(Q,float)
    if p.shape!=(7,) or Q.shape!=(7,7) or not np.isfinite(p).all() or not np.isfinite(Q).all() or not np.isfinite(t) or t<0 or min(p)<0 or abs(sum(p)-1)>1e-10: raise ValueError('invalid state/time')
    scale=max(1,np.linalg.norm(Q,1)); off=Q-np.diag(np.diag(Q))
    if min(off.ravel())<0 or np.max(np.abs(Q.sum(axis=0)))>1e-12*scale or t*scale>1e7: raise ValueError('invalid generator or stiffness')
    r=expm(t*Q)@p
    if min(r)<-1e-10 or abs(sum(r)-1)>1e-10: raise RuntimeError('invalid propagated probabilities')
    return r

def cycle(p,pump,on_us,off_us,**kw):
    return propagate(propagate(p,rate_matrix(pump,**kw),on_us),rate_matrix(0,**kw),off_us)

class Tests(unittest.TestCase):
    def test_generator(self):
        Q=rate_matrix(19.1); np.testing.assert_allclose(Q.sum(axis=0),0,atol=1e-13); self.assertTrue(np.all(Q-np.diag(np.diag(Q))>=0))
    def test_dark_ground(self):
        p=np.array([.2,.3,.5,0,0,0,0]); np.testing.assert_allclose(propagate(p,rate_matrix(0),5),p,atol=1e-12)
    def test_optical_polarization(self):
        p=cycle([1/3]*3+[0]*4,19.1,10,5)
        # Independent steady-state flow balance and analytic dark branching.
        b=np.array([3,2.61,2.61]); isc=np.array([10.6,79.8,79.8]); rad=np.array([64.9,65.3,65.3])
        e=b/isc; g=e*(rad+isc)/19.1
        expected=(g+e*rad/(rad+isc)+(1+sum(e*isc/(rad+isc)))*b/sum(b))/(1+sum(e+g))
        np.testing.assert_allclose(p[:3],expected,atol=1e-11); self.assertGreater(p[0],1/3); self.assertLess(sum(p[3:]),1e-9); self.assertAlmostEqual(sum(p),1)
    def test_zero_pump(self):
        p=np.array([1/3]*3+[0]*4); np.testing.assert_allclose(cycle(p,0,10,5),p,atol=1e-12)
    def test_thermal_balance(self):
        T=.1; B=.02; E=h*np.array([0,D+GAMMA*B,D-GAMMA*B]); p=np.exp(-(E-E.min())/(k*T)); p/=sum(p); p=np.r_[p,[0]*4]; np.testing.assert_allclose(rate_matrix(0,mix=2,T=T,B=B)@p,0,atol=1e-12)
    def test_spin_symmetry(self):
        p=cycle([1/3]*3+[0]*4,19.1,10,5); self.assertAlmostEqual(p[1],p[2])
    def test_composition(self):
        p=np.array([1,0,0,0,0,0,0]); Q=rate_matrix(10); np.testing.assert_allclose(propagate(propagate(p,Q,.1),Q,.2),propagate(p,Q,.3),atol=1e-12)
    def test_bad_rate(self):
        with self.assertRaises(ValueError): rate_matrix(-1)
        with self.assertRaises(ValueError): propagate([1,0,0,0,0,0,0],np.eye(7),1)
