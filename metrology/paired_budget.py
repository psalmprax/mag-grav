"""Exact force-metrology planning and analysis for separate per-block nuisance biases."""
from fractions import Fraction as F

def q(x):
    if type(x) not in (int,str) or len(str(x))>80:
        raise ValueError("use bounded decimal or rational strings")
    return F(x)

def nonnegative(x):
    z=q(x)
    if z<0:raise ValueError("negative uncertainty")
    return z

def _blocks(rows):
    if type(rows) is not list or not 1<=len(rows)<=256:
        raise ValueError("1–256 reference-paired blocks required")
    return rows

def analyze(records):
    # m_i = theta + bias_i + e_i, r_i = bias_i + shared_transfer + f_i.
    blocks=_blocks(records.get("blocks"))
    if "transfer_bound" not in records:
        return {"decision":"not_identified_missing_transfer"}
    d=nonnegative(records["transfer_bound"])
    ends=[]
    for row in blocks:
        delta=q(row["specimen"])-q(row["reference"])
        e=nonnegative(row["specimen_bound"])+nonnegative(row["reference_bound"])
        ends.append((delta-e,delta+e))
    lo=max(a for a,_ in ends);hi=min(b for _,b in ends)
    if lo>hi:return {"decision":"inconsistent_paired_blocks"}
    return {"decision":"sharp_under_model","effect_interval":[str(lo-d),str(hi+d)],
            "differenced_identified_set":[str(lo),str(hi)],
            "shared_systematic_floor":str(d)}

def budget(records):
    blocks=_blocks(records.get("blocks"))
    if "transfer_bound" not in records:
        return {"decision":"not_identified_missing_transfer"}
    d=nonnegative(records["transfer_bound"])
    target=q(records["minimum_meaningful_effect"])
    if target<=0:raise ValueError("minimum meaningful effect must be positive")
    best=min(nonnegative(r["specimen_bound"])+nonnegative(r["reference_bound"])
             for r in blocks)
    half=best+d
    # In a valid experiment the reported intervals may be offset from truth by
    # their full radius; a strict guarantee uses twice the smallest radius.
    # This is also sharp across allowed readings by aligning all errors.
    threshold=2*half
    return {"decision":"guaranteed_at_declared_effect" if target>threshold else "not_guaranteed",
            "worst_case_distance_from_truth":str(threshold),
            "shared_systematic_floor":str(d),
            "best_pair_random_hard_bound":str(best),
            "required_pair_bound_strictly_below":str(target/2-d),
            "transfer_alone_prevents_guarantee":target<=2*d}

if __name__=="__main__":
    from pathlib import Path
    from argparse import ArgumentParser
    import json
    p=ArgumentParser();p.add_argument("mode",choices=("budget","analyze"));p.add_argument("json",type=Path)
    a=p.parse_args()
    print(json.dumps((budget if a.mode=="budget" else analyze)(json.loads(a.json.read_text())),indent=2))
