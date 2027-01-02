"""Bounded synthetic optical calibration with shared affine temporal drift.

The existing static endpoint verifier remains unchanged. This optional
model is only a feasibility/falsification test for an ideal synthetic
optical coordinate calibration; compatibility does not prove accuracy.
"""
from fractions import Fraction
from .optical_ruler_holdout import ID, exact, seal


def _clip(polygon, a, b, c):
    kept = []
    for p, q in zip(polygon, polygon[1:] + polygon[:1]):
        d, e = a*p[0]+b*p[1]-c, a*q[0]+b*q[1]-c
        if d <= 0:
            kept.append(p)
        if (d < 0 < e) or (e < 0 < d):
            alpha = d/(d-e)
            kept.append(tuple(x+alpha*(y-x) for x,y in zip(p,q)))
    return list(dict.fromkeys(kept))


def joint_drift_witness(constraints, uncertainty, drift_bound):
    """Return exact (a,b,d) or None for shared calibration and time drift.

    Each row is (spatial interpolation t, normalized time tau, residual r).
    Require |r-(1-t)*a-t*b-tau*d| <= u, |a|,|b| <= u, |d| <= D.
    Fourier-Motzkin elimination of d produces lower <= upper inequalities
    on a,b. Clip the bounded two-dimensional polygon as in the original
    verifier, then reconstruct a rational d and independently check all rows.
    """
    def rational(v):
        if type(v) not in (int, Fraction):
            raise ValueError("use exact rational constraints")
        return Fraction(v)
    u, D = rational(uncertainty), rational(drift_bound)
    if u < 0 or D < 0:
        raise ValueError("negative uncertainty")
    if len(constraints)>64:
        raise ValueError("holdout budget")
    rows = [tuple(map(rational, row)) for row in constraints]
    if any(not 0<=t<=1 or not -1<=tau<=1 for t,tau,_ in rows):
        raise ValueError("coordinate/time scope")
    polygon = [(-u,-u),(u,-u),(u,u),(-u,u)]
    lower = {(Fraction(0),Fraction(0)): -D}
    upper = {(Fraction(0),Fraction(0)): D}
    for t,tau,r in rows:
        a,b = 1-t,t
        if not tau:
            polygon = _clip(polygon,a,b,r+u)
            polygon = _clip(polygon,-a,-b,u-r)
            if not polygon:
                return None
            continue
        key = -a/tau,-b/tau
        lo,hi = sorted(((r-u)/tau,(r+u)/tau))
        lower[key] = max(lo,lower.get(key,lo))
        upper[key] = min(hi,upper.get(key,hi))
    for (a,b),c in lower.items():
        for (f,g),h in upper.items():
            polygon = _clip(polygon,a-f,b-g,h-c)
            if not polygon:
                return None
    a,b = polygon[0]
    d = max(f*a+g*b+h for (f,g),h in lower.items())
    if not (-u<=a<=u and -u<=b<=u and -D<=d<=D):
        raise ArithmeticError("invalid calibration witness")
    if any(abs(r-(1-t)*a-t*b-tau*d)>u for t,tau,r in rows):
        raise ArithmeticError("invalid shared drift witness")
    return a,b,d


def evaluate_timed(plan, plan_sha, readings, readings_sha):
    """Validate a predeclared synthetic optical calibration and holdout plan."""
    if seal(plan)!=plan_sha or seal(readings)!=readings_sha:
        raise ValueError("unsealed or changed input")
    if plan.get("schema")!="optical-ruler-drift-v2" or plan.get("data_scope")!="synthetic":
        raise ValueError("unsupported schema")
    train, holdout = plan["training"], plan["holdout"]
    if len(train)!=2 or not 2<=len(holdout)<=64:
        raise ValueError("two calibration endpoints and 2–64 holdouts required")
    ids = [row["id"] for row in train+holdout]
    if any(type(x) is not str or not ID.fullmatch(x) for x in ids) or len(set(ids))!=len(ids):
        raise ValueError("invalid or duplicate measurement IDs")
    if set(ids)!=set(readings):
        raise ValueError("incomplete or unexpected readings")
    x0,x1 = (exact(r["reference_mm"]) for r in train)
    if not x0<x1 or any(exact(r["time_fraction"]) for r in train):
        raise ValueError("strict endpoints calibrated at time zero")
    u = exact(plan["reading_uncertainty_mm"])
    D = exact(plan["drift_bound_mm"])
    tolerance = exact(plan["max_residual_uncertainty_mm"])
    if u<0 or D<0 or tolerance<=0:
        raise ValueError("invalid uncertainty budget")
    y0,y1 = (exact(readings[r["id"]]) for r in train)
    if y1-y0<=2*u:
        raise ValueError("positive optical scale not established")
    checks, constraints = [], []
    for row in holdout:
        t = (exact(row["reference_mm"])-x0)/(x1-x0)
        tau = exact(row["time_fraction"])
        if not 0<t<1 or not -1<=tau<=1:
            raise ValueError("holdout coordinate/time scope")
        expected = (1-t)*y0+t*y1
        residual = exact(readings[row["id"]])-expected
        constraints.append((t,tau,residual))
        width = 2*u+abs(tau)*D
        lo,hi = residual-width,residual+width
        checks.append({"id":row["id"],"expected_mm":str(expected),
                       "residual_interval_mm":[str(lo),str(hi)],
                       "consistent":lo<=0<=hi,
                       "informative":-tolerance<=lo<=hi<=tolerance})
    witness = joint_drift_witness(constraints,u,D)
    decision = ("falsified_affine_drift_model" if witness is None else
                "inconclusive_uncertainty" if any(not c["informative"] for c in checks) else
                "consistent_within_declared_assumptions")
    return {"schema":"optical-ruler-drift-receipt-v2","data_scope":"synthetic",
            "plan_sha256":plan_sha,"readings_sha256":readings_sha,
            "decision":decision,"shared_drift_feasible":witness is not None,
            "endpoint_and_drift_witness_mm":None if witness is None else list(map(str,witness)),
            "checks":checks}


if __name__=="__main__":
    import json
    from argparse import ArgumentParser
    from pathlib import Path
    p=ArgumentParser()
    p.add_argument("plan",type=Path)
    p.add_argument("readings",type=Path)
    p.add_argument("--plan-sha256",required=True)
    p.add_argument("--readings-sha256",required=True)
    args=p.parse_args()
    print(json.dumps(evaluate_timed(json.loads(args.plan.read_text()),args.plan_sha256,
                                   json.loads(args.readings.read_text()),args.readings_sha256),indent=2))
