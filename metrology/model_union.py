"""Certified sensitivity of a calibration contrast to declared model alternatives.

Each model uses one identical ordered observation record and a common target;
only its affine coefficients differ. The exact union is conditional on the
record, bounds, and the declared finite set exhausting plausible models.
No claim of physical validity, or inferred physical quantity, is made.
"""
from fractions import Fraction as F
import json
from pathlib import Path
from metrology.force_contrast import exact
from metrology.joint_interval import identify, verify

def documents(record):
    observations=record["observations"]
    target=record["target"]
    models=record["models"]
    if type(observations) is not list or not 1<=len(observations)<=512:
        raise ValueError("1–512 common observations required")
    if type(target) is not list or not 1<=len(target)<=24:
        raise ValueError("1–24 target coefficients required")
    list(map(exact,target))
    if type(models) is not list or not 1<=len(models)<=16:
        raise ValueError("1–16 declared models required")
    bounds=[]
    for row in observations:
        lo,hi=exact(row["lower"]),exact(row["upper"])
        if lo>hi: raise ValueError("reversed observation bounds")
        bounds.append((str(lo),str(hi)))
    labels=set()
    for model in models:
        label=model["id"]
        coefficients=model["coefficients"]
        if type(label) is not str or not label or len(label)>80 or label in labels:
            raise ValueError("invalid or duplicate model ID")
        labels.add(label)
        if type(coefficients) is not list or len(coefficients)!=len(bounds):
            raise ValueError("model must use the complete common record")
        rows=[]
        for c,(lo,hi) in zip(coefficients,bounds,strict=True):
            if type(c) is not list or len(c)!=len(target): raise ValueError("model dimension mismatch")
            list(map(exact,c))
            rows.append({"coefficients":c,"lower":lo,"upper":hi})
        yield label,{"rows":rows,"target":target}

def summary(results):
    unresolved=[]; rejected=[]; spans=[]
    for result in results:
        label,r=result["id"],result["certificate"]
        if r["status"]=="inconsistent": rejected.append(label)
        elif r["status"]=="bounded": spans.append(tuple(map(exact,r["interval"])))
        else: unresolved.append(label)
    merged=[]
    for lo,hi in sorted(spans):
        if merged and lo<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(merged[-1][1],hi))
        else: merged.append((lo,hi))
    # No exclusion if any model is unresolved, even with bounded others.
    status=("unresolved" if unresolved else "all_inconsistent" if not merged else "bounded")
    return {"status":status,"certified_components":[list(map(str,x)) for x in merged],
            "rejected_models":rejected,"unresolved_models":unresolved,
            "zero_excluded_under_declared_models":status=="bounded" and all(not lo<=0<=hi for lo,hi in merged)}

def analyze(record):
    results=[]
    for label,doc in documents(record):
        r=identify(doc)
        results.append({"id":label,"certificate":r})
    out={"models":results,**summary(results)}
    if out["status"]!="unresolved" and not verify_union(record,out):
        raise AssertionError("independent union check failed")
    return out

def verify_union(record,out):
    """Check all per-model certificates and exact union; solver never called."""
    try:
        docs=list(documents(record)); results=out["models"]
        if type(results) is not list or len(results)!=len(docs): return False
        for (label,doc),r in zip(docs,results,strict=True):
            if r["id"]!=label or not verify(doc,r["certificate"]): return False
        expected=summary(results)
        # A null witness proves structural uncertainty only, not feasibility;
        # numeric abstention is never a certificate and is not accepted here.
        return all(type(out[k]) is type(v) and out[k]==v for k,v in expected.items())
    except (TypeError,KeyError,ValueError,IndexError,ZeroDivisionError,OverflowError):
        return False

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record",type=Path); args=parser.parse_args()
    print(json.dumps(analyze(json.loads(args.record.read_text())),indent=2))
