"""Sharp bounded-error analysis of a shared bias against independent references."""
from fractions import Fraction as F

def q(v):
    if type(v) not in (int,str) or len(str(v))>80:
        raise ValueError("use bounded decimal or rational strings")
    return F(v)

def slab(readings):
    if type(readings) is not list or not 1<=len(readings)<=256:
        raise ValueError("1–256 readings in an observed channel required")
    x=[]
    for row in readings:
        y,e=q(row["estimate"]),q(row["hard_error_bound"])
        if e<0:raise ValueError("negative individual bound")
        x.append((y-e,y+e))
    return max(a for a,_ in x),min(b for _,b in x)

def solve(document):
    """The registered model is specimen=effect+bias; reference=bias+transfer."""
    specimens=document.get("specimen")
    if not specimens:return {"decision":"missing_specimen_channel"}
    mlo,mhi=slab(specimens)
    if mlo>mhi:return {"decision":"incompatible_specimen_channels"}
    if not document.get("reference") or "shared_transfer_bound" not in document:
        return {"decision":"effect_not_identified"}
    rlo,rhi=slab(document["reference"])
    if rlo>rhi:return {"decision":"incompatible_reference_channels"}
    d=q(document["shared_transfer_bound"])
    if d<0:raise ValueError("negative shared transfer bound")
    aim=(mlo-rhi-d,mhi-rlo+d)
    # Construct feasible endpoints; true values of the observed channel means
    # are specimen_sum and reference_sum, already constrained by slab().
    witness=[
        dict(effect=str(aim[0]),bias=str(rhi+d),transfer=str(-d)),
        dict(effect=str(aim[1]),bias=str(rlo-d),transfer=str(d))]
    return {"decision":"bounded_under_declared_assumptions",
            "effect_interval":list(map(str,aim)),"endpoint_witnesses":witness}

def verify_witness(document,w):
    a,b,d=map(q,(w["effect"],w["bias"],w["transfer"]))
    if abs(d)>q(document["shared_transfer_bound"]):return False
    for name,pred in (("specimen",a+b),("reference",b+d)):
        for row in document[name]:
            if abs(q(row["estimate"])-pred)>q(row["hard_error_bound"]):return False
    return True

if __name__=="__main__":
    import json
    from pathlib import Path
    from sys import argv
    print(json.dumps(solve(json.loads(Path(argv[1]).read_text())),indent=2))
