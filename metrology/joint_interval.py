"""Sharp, certificate-backed identified sets for bounded affine calibration records.

This is generic, offline analysis of synthetic or already-recorded readouts.
It neither operates instruments nor validates physical calibration assumptions.
All values share consistent user-declared units, not an inferred physical force.
"""
from fractions import Fraction as F
import json
from pathlib import Path
from metrology.force_contrast import exact, solve

MAX_ROWS, MAX_PARAMS = 512, 24


def dot(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),F(0))


def _model(document):
    raw=document.get("rows"); target_raw=document.get("target")
    if type(raw) is not list or not 1<=len(raw)<=MAX_ROWS:
        raise ValueError("1–512 calibrated observation rows required")
    if type(target_raw) is not list or not 1<=len(target_raw)<=MAX_PARAMS:
        raise ValueError("1–24 target coefficients required")
    c=list(map(exact,target_raw));n=len(c);a=[];b=[]
    for row in raw:
        if type(row) is not dict or type(row.get("coefficients")) is not list:
            raise ValueError("observation rows require explicit coefficient lists")
        v=list(map(exact,row["coefficients"]))
        if len(v)!=n:raise ValueError("coefficient dimension mismatch")
        l,h=exact(row["lower"]),exact(row["upper"])
        if l>h:raise ValueError("lower exceeds upper")
        a.append(v)
        # Interleaved +/- inequalities. The verifier derives these afresh.
        b.extend((h,-l))
    A=[v for r in a for v in (r,[-x for x in r])]
    return a,A,b,c


def rref(rows):
    mat=[list(r) for r in rows]; n=len(mat[0]); k=0;piv=[]
    for j in range(n):
        i=next((i for i in range(k,len(mat)) if mat[i][j]),None)
        if i is None:continue
        mat[k],mat[i]=mat[i],mat[k]
        factor=mat[k][j];mat[k]=[x/factor for x in mat[k]]
        for i in range(len(mat)):
            if i==k:continue
            f=mat[i][j]
            if f:mat[i]=[x-f*y for x,y in zip(mat[i],mat[k],strict=True)]
        piv.append(j);k+=1
        if k==len(mat):break
    return mat[:k],piv


def row_basis(rows, order, count):
    """Select an exactly independent set from a numerically suggested order."""
    piv={};idx=[]
    for j in order:
        v=list(rows[j])
        for k,r in sorted(piv.items()):
            # Existing pivot rows have zero in all earlier pivot columns.
            f=v[k]
            if f:v=[x-f*y for x,y in zip(v,r,strict=True)]
        k=next((k for k,x in enumerate(v) if x),None)
        if k is None:continue
        piv[k]=[x/v[k] for x in v];idx.append(j)
        if len(idx)==count:return idx
    return None


def _expanded(coords,piv,n):
    x=[F(0)]*n
    for j,v in zip(piv,coords,strict=True):x[j]=v
    return x


def _verify_bound(A,b,c,cert,sign):
    n=len(c);params=cert["parameters"];multipliers=cert["dual"]
    if type(params) is not list or type(multipliers) is not list or len(params)!=n or len(multipliers)!=len(b):return False
    x=list(map(exact,params));lam=list(map(exact,multipliers));value=exact(cert["value"])
    if any(t<0 for t in lam):
        return False
    if any(dot(r,x)>h for r,h in zip(A,b,strict=True)):return False
    if any(dot(lam,col)!=sign*v for col,v in zip(zip(*A,strict=True),c,strict=True)):return False
    return dot(c,x)==value and dot(lam,b)==sign*value


def verify(document,result):
    """Pure-rational independent checker; never calls SciPy or the solver."""
    try:
        a,A,b,c=_model(document);n=len(c);status=result["status"]
        if "rank" in result and (type(result["rank"]) is not int or result["rank"]!=len(rref(a)[1])):return False
        if status=="bounded":
            lo,hi=result["interval"]
            return (_verify_bound(A,b,c,result["lower_certificate"],-1)
                and _verify_bound(A,b,c,result["upper_certificate"],1)
                and exact(lo)==exact(result["lower_certificate"]["value"])
                and exact(hi)==exact(result["upper_certificate"]["value"])
                and exact(lo)<=exact(hi))
        if status=="inconsistent":
            raw_lam=result["farkas"]
            if type(raw_lam) is not list or len(raw_lam)!=len(b):return False
            lam=list(map(exact,raw_lam))
            return (all(t>=0 for t in lam)
                and all(dot(lam,col)==0 for col in zip(*A,strict=True))
                and dot(lam,b)<0)
        if status=="not_identified":
            raw_v=result["null_direction"]
            if type(raw_v) is not list or len(raw_v)!=n:return False
            v=list(map(exact,raw_v))
            return all(dot(row,v)==0 for row in a) and dot(c,v)!=0
        return False
    except (ValueError,TypeError,KeyError,ZeroDivisionError,OverflowError):
        return False


def _farkas(A,b,Ar):
    """Use a numerical proposal, certify a rational normalized Farkas witness."""
    from scipy.optimize import linprog
    r=len(Ar[0]);m=len(b)
    columns=[[*row,F(1)] for row in Ar]
    eq=list(zip(*columns,strict=True));target=[F(0)]*r+[F(1)]
    res=linprog(list(map(float,b)),A_eq=[list(map(float,row)) for row in eq],
                b_eq=list(map(float,target)),bounds=(0,None),method="highs")
    if not res.success or res.fun>=0:return None
    order=sorted(range(m),key=lambda j:(res.x[j]<=1e-10,abs(res.lower.marginals[j]),-res.x[j],j))
    idx=row_basis(columns,order,r+1)
    if idx is None:return None
    try:values=solve(list(zip(*(columns[i] for i in idx),strict=True)),target)
    except ValueError:return None
    lam=[F(0)]*m
    for i,v in zip(idx,values,strict=True):lam[i]=v
    if any(v<0 for v in lam) or any(dot(lam,col)!=0 for col in zip(*A,strict=True)) or dot(lam,b)>=0:
        return None
    return {"status":"inconsistent","farkas":list(map(str,lam))}


def _endpoint(A,b,c,Ar,cr,piv,sign):
    """Endpoint proposal by floating LP; exact reconstruction and dual check."""
    from scipy.optimize import linprog
    r=len(piv);m=len(b);n=len(c)
    if r==0:
        x=[F(0)]*n;lam=[F(0)]*m
        return {"value":"0","parameters":list(map(str,x)),"dual":list(map(str,lam))},False
    res=linprog([-sign*float(v) for v in cr],A_ub=[list(map(float,row)) for row in Ar],
                b_ub=list(map(float,b)),bounds=(None,None),method="highs")
    if res.status==2:return None,True
    if not res.success:return None,False
    residual=list(res.ineqlin.residual);dual=list(-res.ineqlin.marginals)
    # Positive dual entries often directly identify the right exact active
    # basis. Add nearly tight rows to make the basis full rank.
    orders=[
        sorted(range(m),key=lambda j:(dual[j]<=1e-10,abs(residual[j]),-dual[j],j)),
        sorted(range(m),key=lambda j:(abs(residual[j]),-dual[j],j)),
        sorted(range(m),key=lambda j:(dual[j]<=1e-12,-dual[j],abs(residual[j]),j)),
    ]
    for order in orders:
        idx=row_basis(Ar,order,r)
        if idx is None:continue
        B=[Ar[j] for j in idx]
        try:
            xp=solve(B,[b[j] for j in idx])
            ld=solve(list(zip(*B,strict=True)),[sign*v for v in cr])
        except ValueError:continue
        x=_expanded(xp,piv,n);lam=[F(0)]*m
        for j,v in zip(idx,ld,strict=True):lam[j]=v
        cert={"value":str(dot(c,x)),"parameters":list(map(str,x)),"dual":list(map(str,lam))}
        if _verify_bound(A,b,c,cert,sign):return cert,False
    return None,False


def identify(document):
    """Return a sharp interval or a certified reason that inference cannot proceed.

    If the numerical proposal cannot be reconstructed, the function abstains.
    Null directions prove structural nonidentifiability only; they do not
    establish feasibility of the observation record.
    """
    a,A,b,c=_model(document);n=len(c)
    rr,piv=rref(a);rank=len(piv)
    reconstruction=[sum((c[k]*row[j] for row,k in zip(rr,piv,strict=True)),F(0)) for j in range(n)]
    if reconstruction!=c:
        j=next(j for j in range(n) if reconstruction[j]!=c[j])
        v=[F(0)]*n;v[j]=F(1)
        for k,row in zip(piv,rr,strict=True):v[k]=-row[j]
        result={"status":"not_identified","null_direction":list(map(str,v)),"rank":rank,
                "reason":"target not in observed row space; feasibility not asserted"}
        return result if verify(document,result) else {"status":"abstain_unverified"}
    Ar=[[row[k] for k in piv] for row in A];cr=[c[k] for k in piv]
    if rank==0:
        if any(h<0 for h in b):
            i=next(i for i,h in enumerate(b) if h<0);lam=[F(0)]*len(b);lam[i]=F(1)
            result={"status":"inconsistent","farkas":list(map(str,lam))}
            return result if verify(document,result) else {"status":"abstain_unverified"}
    try:
        lower,infeasible=_endpoint(A,b,c,Ar,cr,piv,-1)
        if infeasible:
            result=_farkas(A,b,Ar)
            if result is None:return {"status":"abstain_unverified","reason":"numeric infeasibility not certified"}
            return result if verify(document,result) else {"status":"abstain_unverified"}
        upper,upper_infeasible=_endpoint(A,b,c,Ar,cr,piv,1)
    except (ImportError,OverflowError,ValueError,TypeError):
        return {"status":"abstain_unverified","reason":"numerical proposal unavailable"}
    if lower is None or upper is None or upper_infeasible:
        return {"status":"abstain_unverified","reason":"candidate basis did not yield exact endpoint proof"}
    result={"status":"bounded","interval":[lower["value"],upper["value"]],
            "lower_certificate":lower,"upper_certificate":upper,"rank":rank}
    return result if verify(document,result) else {"status":"abstain_unverified"}


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations",type=Path);args=parser.parse_args()
    print(json.dumps(identify(json.loads(args.observations.read_text())),indent=2))
