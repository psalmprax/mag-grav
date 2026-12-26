"""Civilian synthetic dissipative nonlinear dynamics under missing observations.
NaNs are omitted, never silently filled. Clean held-out states test
generalization; sign constraints are conditional on the declared model family.
"""
import numpy as np
from scipy.optimize import least_squares, lsq_linear

def design(X):return np.column_stack((X[:,0],X[:,1],X[:,0]**3))
def fit(X,y,robust,constrained=True):
    X=np.asarray(X,float);y=np.asarray(y,float)
    if X.ndim!=2 or X.shape[1]!=2 or y.shape!=(len(X),):raise ValueError("shape")
    good=np.isfinite(X).all(axis=1)&np.isfinite(y)
    A=design(X[good]);b=-y[good]
    if not np.isfinite(A).all():raise ValueError("nonfinite design")
    if len(A)<12 or np.linalg.matrix_rank(A)<3:raise ValueError("unidentifiable")
    ordinary=np.linalg.lstsq(A,b,rcond=None)[0]
    if not np.isfinite(ordinary).all():raise ValueError("nonfinite fit")
    if not robust:
        if not constrained:return ordinary
        fit_result=lsq_linear(A,b,bounds=(0,np.inf))
        if not fit_result.success or not np.isfinite(fit_result.x).all() or np.any(fit_result.x<0):raise ValueError("constrained fit failed")
        return fit_result.x
    # Noise scale from median absolute residual; positive coefficients imply
    # dE/dt=-c*v^2 for this unforced oscillator, not arbitrary magnets.
    residual=A@ordinary-b
    scale=max(1e-6,1.4826*np.median(np.abs(residual-np.median(residual))))
    r=least_squares(lambda c:A@c-b,np.maximum(ordinary,1e-8) if constrained else ordinary,bounds=(0,np.inf) if constrained else (-np.inf,np.inf),loss="soft_l1",f_scale=scale)
    if not r.success or not np.isfinite(r.x).all():raise ValueError("fit failed")
    return r.x

def experiment(seeds=32):
    rows=[]
    for seed in range(seeds):
        r=np.random.default_rng(seed+9050);coef=r.uniform([.3,.05,.1],[1.8,.7,1.1])
        X=r.uniform(-1,1,(400,2));y=-design(X)@coef+r.normal(0,.035,len(X))
        y[r.choice(len(y),40,replace=False)]+=r.normal(0,3,40)
        y[r.choice(len(y),100,replace=False)]=np.nan
        for j in range(2):X[r.choice(len(y),40,replace=False),j]=np.nan
        Xt=r.uniform(-2,2,(400,2));truth=-design(Xt)@coef
        a,b,u=fit(X,y,False,constrained=False),fit(X,y,True),fit(X,y,True,constrained=False)
        rows.append({"seed":seed,"observed":int((np.isfinite(X).all(axis=1)&np.isfinite(y)).sum()),
                     "ols_rmse":float(np.sqrt(np.mean((-design(Xt)@a-truth)**2))),
                     "robust_rmse":float(np.sqrt(np.mean((-design(Xt)@b-truth)**2))),
                     "unconstrained_robust_rmse":float(np.sqrt(np.mean((-design(Xt)@u-truth)**2))),
                     "dissipation_identity_max_error":float(np.max(np.abs(Xt[:,1]*(-design(Xt)@b+b[0]*Xt[:,0]+b[2]*Xt[:,0]**3)+b[1]*Xt[:,1]**2))),
                     "nonnegative":bool(np.all(b>=0))})
    return {"seeds":seeds,"mean_ols_rmse":float(np.mean([x["ols_rmse"] for x in rows])),
            "mean_robust_rmse":float(np.mean([x["robust_rmse"] for x in rows])),
            "robust_wins":sum(x["robust_rmse"]<x["ols_rmse"] for x in rows),
            "mean_unconstrained_robust_rmse":float(np.mean([x["unconstrained_robust_rmse"] for x in rows])),
            "max_energy_identity_error":max(x["dissipation_identity_max_error"] for x in rows),"rows":rows}
if __name__=="__main__":
    import json
    print(json.dumps(experiment(),indent=2))
