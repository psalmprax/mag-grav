"""Exact bounded synthetic optical calibration with fixed piecewise temporal drift.

Synthetic coordinate calibration only. Neither compatibility nor a rational
witness establishes measured accuracy or external provenance.
"""
from fractions import Fraction
from .optical_ruler_holdout import ID, exact, seal
from .optical_ruler_drift import _clip


def piecewise_witness(constraints, uncertainty, drift_bound, change_bound):
    """Return exact (a,b,d_minus,d_plus), or None under a predeclared model.

    Each row is (spatial interpolation t, normalized time tau, residual r).
    Require |r-(1-t)*a-t*b-tau*d_sign(tau)|<=u, |a|,|b|<=u,
    |d_minus|,|d_plus|<=D and |d_plus-d_minus|<=J. At tau=0 both
    branches share one intercept; the model cannot fit a discontinuity.

    For fixed endpoints, each slope has an interval [L,U]. Existence is
    equivalent to L_minus<=U_minus, L_plus<=U_plus, L_minus<=U_plus+J,
    L_plus<=U_minus+J. These expand into rational half-planes on a,b.
    """
    def rational(v):
        if type(v) not in (int, Fraction):
            raise ValueError("use exact rational constraints")
        return Fraction(v)

    u,D,J=map(rational,(uncertainty,drift_bound,change_bound))
    if u<0 or D<0 or not 0<=J<=2*D:
        raise ValueError("invalid uncertainty or slope-change bound")
    if len(constraints)>64:
        raise ValueError("holdout budget")
    rows=[tuple(map(rational,row)) for row in constraints]
    if any(not 0<=t<=1 or not -1<=tau<=1 for t,tau,_ in rows):
        raise ValueError("coordinate/time scope")

    zero=(Fraction(0),Fraction(0))
    polygon=[(-u,-u),(u,-u),(u,u),(-u,u)]
    lower=[{zero:-D},{zero:-D}]
    upper=[{zero:D},{zero:D}]
    for t,tau,r in rows:
        a,b=1-t,t
        if not tau:
            polygon=_clip(polygon,a,b,r+u)
            polygon=_clip(polygon,-a,-b,u-r)
            if not polygon:
                return None
            continue
        i=int(tau>0)
        key=-a/tau,-b/tau
        lo,hi=sorted(((r-u)/tau,(r+u)/tau))
        lower[i][key]=max(lo,lower[i].get(key,lo))
        upper[i][key]=min(hi,upper[i].get(key,hi))
    # Exact shared calibration: all pair inequalities are required, not just
    # per-reading or per-time intervals. Same branch has zero allowance;
    # across branches, the predeclared maximum slope change is permitted.
    for i in range(2):
        for j in range(2):
            allowance=J if i!=j else Fraction(0)
            for (a,b),c in lower[i].items():
                for (f,g),h in upper[j].items():
                    polygon=_clip(polygon,a-f,b-g,h-c+allowance)
                    if not polygon:
                        return None
    a,b=polygon[0]
    L=[max(f*a+g*b+h for (f,g),h in l.items()) for l in lower]
    d_minus=max(L[0],L[1]-J)
    d_plus=max(L[1],d_minus-J)
    if not (-u<=a<=u and -u<=b<=u and -D<=d_minus<=D and -D<=d_plus<=D
            and abs(d_plus-d_minus)<=J):
        raise ArithmeticError("invalid piecewise calibration witness")
    for t,tau,r in rows:
        d=d_plus if tau>0 else d_minus
        if abs(r-(1-t)*a-t*b-tau*d)>u:
            raise ArithmeticError("invalid piecewise holdout witness")
    return a,b,d_minus,d_plus


def evaluate_piecewise(plan,plan_sha,readings,readings_sha):
    """Predeclared synthetic model; sealed readings and plan checked separately."""
    if seal(plan)!=plan_sha or seal(readings)!=readings_sha:
        raise ValueError("unsealed or changed input")
    if plan.get("schema")!="optical-ruler-piecewise-v3" or plan.get("data_scope")!="synthetic":
        raise ValueError("unsupported schema")
    train,holdout=plan["training"],plan["holdout"]
    if len(train)!=2 or not 2<=len(holdout)<=64:
        raise ValueError("two calibration endpoints and 2–64 holdouts required")
    ids=[row["id"] for row in train+holdout]
    if any(type(x) is not str or not ID.fullmatch(x) for x in ids) or len(set(ids))!=len(ids):
        raise ValueError("invalid or duplicate measurement IDs")
    if set(ids)!=set(readings):
        raise ValueError("incomplete or unexpected readings")
    x0,x1=(exact(r["reference_mm"]) for r in train)
    if not x0<x1 or any(exact(r["time_fraction"]) for r in train):
        raise ValueError("strict endpoints calibrated at time zero")
    u=exact(plan["reading_uncertainty_mm"])
    D=exact(plan["drift_bound_mm"])
    J=exact(plan["slope_change_bound_mm"])
    tolerance=exact(plan["max_residual_uncertainty_mm"])
    if u<0 or D<0 or not 0<=J<=2*D or tolerance<=0:
        raise ValueError("invalid uncertainty budget")
    y0,y1=(exact(readings[r["id"]]) for r in train)
    if y1-y0<=2*u:
        raise ValueError("positive optical scale not established")
    checks,rows=[],[]
    for row in holdout:
        t=(exact(row["reference_mm"])-x0)/(x1-x0)
        tau=exact(row["time_fraction"])
        if not 0<t<1 or not -1<=tau<=1:
            raise ValueError("holdout coordinate/time scope")
        expected=(1-t)*y0+t*y1
        residual=exact(readings[row["id"]])-expected
        rows.append((t,tau,residual))
        width=2*u+abs(tau)*D
        lo,hi=residual-width,residual+width
        checks.append({"id":row["id"],"expected_mm":str(expected),
                       "residual_interval_mm":[str(lo),str(hi)],
                       "consistent":lo<=0<=hi,
                       "informative":-tolerance<=lo<=hi<=tolerance})
    witness=piecewise_witness(rows,u,D,J)
    decision=("falsified_piecewise_drift_model" if witness is None else
              "inconclusive_uncertainty" if any(not c["informative"] for c in checks) else
              "consistent_within_declared_assumptions")
    return {"schema":"optical-ruler-piecewise-receipt-v3","data_scope":"synthetic",
            "plan_sha256":plan_sha,"readings_sha256":readings_sha,"decision":decision,
            "shared_piecewise_feasible":witness is not None,
            "endpoint_and_slopes_witness_mm":None if witness is None else list(map(str,witness)),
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
    print(json.dumps(evaluate_piecewise(json.loads(args.plan.read_text()),args.plan_sha256,
                                       json.loads(args.readings.read_text()),args.readings_sha256),indent=2))
