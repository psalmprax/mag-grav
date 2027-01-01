"""Causal syndrome-only calibration inference and bounded control advisory.

The hidden regimes represent modeled channels, not measured physical controls.
No logical-error labels enter the filter, and no physical pulses are actuated.
"""
import numpy as np

class RegimeFilter:
    def __init__(self,likelihood,transition=None):
        a=np.asarray(likelihood,dtype=float)
        if a.ndim!=2 or len(a)<2 or not np.isfinite(a).all() or a.min()<-1e-12 or not np.allclose(a.sum(1),1,atol=1e-8):raise ValueError("likelihood")
        self.likelihood=np.maximum(a,1e-300);self.k=len(a)
        self.t=np.asarray(transition if transition is not None else .85*np.eye(self.k)+.15/self.k,dtype=float)
        if self.t.shape!=(self.k,self.k) or not np.isfinite(self.t).all() or self.t.min()<0 or not np.allclose(self.t.sum(1),1):raise ValueError("transition probabilities")
        self.weights=np.full(self.k,1/self.k)
        self.epoch=0
    def update(self,pilot):
        ix=np.asarray(pilot)
        if ix.ndim!=1 or not np.issubdtype(ix.dtype,np.integer) or not len(ix) or ix.min()<0 or ix.max()>=self.likelihood.shape[1]:raise ValueError("pilot indices")
        prediction=self.weights@self.t;counts=np.bincount(ix,minlength=self.likelihood.shape[1])
        log=np.log(np.maximum(prediction,1e-300))+np.log(self.likelihood)@counts
        w=np.exp(log-log.max());self.weights=w/w.sum();self.epoch+=1
        return self.weights.copy()
    def advisory(self,prior_action,confidence=.95,min_dwell=2,dwell=0):
        """Review recommendation only, never automatic calibration execution."""
        if not 0<confidence<=1 or type(min_dwell)is not int or min_dwell<0 or type(dwell)is not int or dwell<0 or (prior_action is not None and (type(prior_action)is not int or not 0<=prior_action<self.k)):raise ValueError("advisory domain")
        a=int(self.weights.argmax())
        if self.weights[a]<confidence or dwell<min_dwell:return dict(action=prior_action,request_recalibration=False,confidence=float(self.weights[a]))
        return dict(action=a,request_recalibration=a!=prior_action,confidence=float(self.weights[a]))

class MultiProbeFilter:
    """Independent pilot streams conditioned on a shared latent regime."""
    def __init__(self,likelihoods):
        self.filters=[RegimeFilter(v) for v in likelihoods]
        if not self.filters or len({f.k for f in self.filters})!=1:raise ValueError("probe dimensions")
        self.k=self.filters[0].k;self.weights=np.full(self.k,1/self.k)
        self.t=self.filters[0].t
    def update(self,pilots):
        if len(pilots)!=len(self.filters):raise ValueError("probe census")
        log=np.log(np.maximum(self.weights@self.t,1e-300))
        for f,ix in zip(self.filters,pilots):
            ix=np.asarray(ix)
            if ix.ndim!=1 or not np.issubdtype(ix.dtype,np.integer) or not len(ix) or ix.min()<0 or ix.max()>=f.likelihood.shape[1]:raise ValueError("pilot")
            log+=np.log(f.likelihood)@np.bincount(ix,minlength=f.likelihood.shape[1])
        w=np.exp(log-log.max());self.weights=w/w.sum();return self.weights.copy()
    def choose(self,risk,previous,penalty=.003):
        a=np.asarray(risk,dtype=float)
        if a.ndim!=2 or a.shape[1]!=self.k or a.min()<0 or a.max()>1 or not np.isfinite(a).all() or type(previous)is not int or not 0<=previous<len(a) or not 0<=penalty<=1:raise ValueError("risk")
        loss=a@self.weights+penalty*(np.arange(len(a))!=previous)
        return int(loss.argmin()),loss
