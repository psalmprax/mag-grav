"""Linear diagnostic with known measurement covariance and bounded additive artifacts.
Not a gravity detector: an omitted gravity-correlated artifact is not identifiable.
"""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import norm
import unittest

def fit(X,y,cov,artifact_bounds,contrast,confidence=.95,condition_limit=1e8):
    X,y,C,b,c=map(lambda a:np.asarray(a,dtype=float),(X,y,cov,artifact_bounds,contrast))
    if X.ndim!=2: raise ValueError('matrix required')
    n,p=X.shape
    if not n>=p>0 or y.shape!=(n,) or C.shape!=(n,n) or b.shape!=(n,) or c.shape!=(p,) or not all(np.all(np.isfinite(a)) for a in (X,y,C,b,c)) or np.any(b<0) or not 0<confidence<1 or not np.isfinite(condition_limit) or condition_limit<=1: raise ValueError('invalid input')
    if not np.allclose(C,C.T,rtol=1e-12,atol=0): raise ValueError('covariance not symmetric')
    try: L=np.linalg.cholesky(C)
    except np.linalg.LinAlgError as e: raise ValueError('covariance not positive definite') from e
    W=solve_triangular(L,X,lower=True); z=solve_triangular(L,y,lower=True)
    scales=np.linalg.norm(W,axis=0)
    if np.any(scales==0): raise ValueError('unidentifiable design')
    U,s,Vt=np.linalg.svd(W/scales,full_matrices=False)
    if s[-1]<=s[0]*max(W.shape)*np.finfo(float).eps or s[0]/s[-1]>condition_limit: raise ValueError('unidentifiable or ill-conditioned design')
    pinv=(Vt.T/s)@U.T; pinv=pinv/scales[:,None]
    theta=pinv@z; weights=solve_triangular(L.T,c@pinv,lower=False)
    est=float(c@theta); se=float(np.linalg.norm(c@pinv)); worst=float(np.abs(weights)@b)
    half=norm.ppf((1+confidence)/2)*se+worst
    residual=z-W@theta
    return {'estimate':est,'standard_error':se,'bounded_bias':worst,'interval':(est-half,est+half),'excludes_zero':bool(abs(est)>half),'condition':float(s[0]/s[-1]),'chi_squared':float(residual@residual),'dof':n-p,'weights':weights,'coefficients':theta}

class Tests(unittest.TestCase):
    def setUp(self):
        self.X=np.array([(d,g,1) for d in (-1,0,1) for g in (-1,1)]); self.C=np.eye(6)*1e-18; self.c=[0,1,0]
    def test_recover(self):
        r=fit(self.X,self.X@[2e-9,5e-9,1e-9],self.C,np.zeros(6),self.c); self.assertAlmostEqual(r['estimate'],5e-9,places=18); self.assertTrue(r['excludes_zero'])
    def test_bounded_bias(self):
        r=fit(self.X,self.X@[2e-9,5e-9,1e-9],self.C,np.ones(6)*6e-9,self.c); self.assertFalse(r['excludes_zero']); self.assertAlmostEqual(r['bounded_bias'],6e-9,places=18)
    def test_confounded(self):
        with self.assertRaises(ValueError): fit(np.column_stack([self.X,self.X[:,1]]),np.zeros(6),self.C,np.zeros(6),[0,1,0,0])
    def test_covariance(self):
        C=self.C+np.outer(self.X[:,1],self.X[:,1])*1e-18
        r=fit(self.X,np.zeros(6),C,np.zeros(6),self.c); self.assertAlmostEqual(r['standard_error']**2,1e-18*(1+1/6),places=27)
    def test_weights(self):
        r=fit(self.X,np.zeros(6),self.C,np.zeros(6),self.c); np.testing.assert_allclose(r['weights']@self.X,self.c,atol=1e-12)
    def test_invalid_cov(self):
        with self.assertRaises(ValueError): fit(self.X,np.zeros(6),-self.C,np.zeros(6),self.c)
    def test_near_confounded(self):
        X=self.X.astype(float); X[:,1]=X[:,0]+1e-10*X[:,1]
        with self.assertRaises(ValueError): fit(X,np.zeros(6),self.C,np.zeros(6),self.c)
