"""Minimum-error linear contrast with an exact rational primal-dual certificate."""
from fractions import Fraction as F
from metrology.force_contrast import solve

def dot(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),F(0))

def verify(columns, target, limits, weights, dual):
    """Does not call or trust the numerical optimizer."""
    if len(columns) != len(weights) or len(weights) != len(limits): return False
    if len(target) != len(dual) or any(len(c)!=len(target) for c in columns): return False
    if any(v<0 for v in limits): return False
    if any(dot(weights,row)!=v for row,v in zip(zip(*columns,strict=True),target,strict=True)): return False
    if any(abs(dot(c,dual))>e for c,e in zip(columns,limits,strict=True)): return False
    return dot(list(map(abs,weights)),limits)==dot(target,dual)

def min_error(columns, target, limits):
    """Returns (weights, dual), or None if no exact certificate is reconstructed."""
    try:
        from scipy.optimize import linprog
    except ImportError:
        return None
    cols=list(columns); n=len(cols); m=len(target)
    signed=cols+[tuple(-v for v in c) for c in cols]; edges=list(limits)*2
    rows=list(zip(*signed,strict=True))
    res=linprog(list(map(float,edges)),A_eq=[list(map(float,r)) for r in rows],
                b_eq=list(map(float,target)),bounds=(0,None),method="highs")
    if not res.success: return None
    # Positive solution variables first, then nearly tight nonbasic ones.
    order=sorted(range(2*n),key=lambda j:(res.x[j]<=1e-10,
                                         abs(res.lower.marginals[j]),-res.x[j],j))
    # Numerical results are suggestions only. Construct independent columns exactly.
    pivots={};basis=[]
    for j in order:
        v=list(signed[j])
        for k,r in sorted(pivots.items()):
            v=[a-v[k]*b for a,b in zip(v,r,strict=True)]
        k=next((k for k,x in enumerate(v) if x),None)
        if k is None: continue
        pivots[k]=[x/v[k] for x in v];basis.append(j)
        if len(basis)==m:break
    if len(basis)!=m: return None
    B=[signed[j] for j in basis]
    try:
        x=solve(list(zip(*B,strict=True)),target)
        dual=solve(B,[edges[j] for j in basis])
    except ValueError:
        return None
    if any(v<0 for v in x): return None
    w=[F(0)]*n
    for j,v in zip(basis,x,strict=True):
        w[j%n]+=v if j<n else -v
    return (w,dual) if verify(cols,target,limits,w,dual) else None

def analyze_certified(document):
    """Readout only; it cannot establish that the calibration assumptions hold."""
    from metrology.force_contrast import analyze, exact, LABELS
    base=analyze(document)
    if base["result"]=="not_identified":return base
    rows=document["readings"]; t0=exact(rows[0]["t"])
    columns=[]
    for i,r in enumerate(rows):
        t=exact(r["t"])-t0; s,p=LABELS[i]
        columns.append((F(1),t,t*t,F(s),F(p),F(s*p)))
    target=[F(0)]*5+[F(1)]
    err=[exact(r["error_bound_uN"]) for r in rows]
    cert=min_error(columns,target,err)
    if cert is None:
        return dict(base,weighting="exact_moment_only_no_minimax_certificate")
    w,dual=cert
    obs=[exact(r["force_uN"]) for r in rows]
    d=exact(document["independent_artifact_bound_uN"])
    signed=dot(w,obs); noise=dot(list(map(abs,w)),err)
    left,right=signed-noise-d,signed+noise+d
    return dict(base,weighting="certified_minimax_linear",weights=list(map(str,w)),dual=list(map(str,dual)),
                result="zero_excluded_under_supplied_bounds" if left>0 or right<0 else "zero_not_excluded",
                interaction_uN=str(signed),interval_uN=[str(left),str(right)],
                noise_halfwidth_uN=str(noise),moment_only_halfwidth_uN=base["noise_halfwidth_uN"])

if __name__=="__main__":
    import json
    from pathlib import Path
    from sys import argv
    print(json.dumps(analyze_certified(json.loads(Path(argv[1]).read_text())),indent=2))
