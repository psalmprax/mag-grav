"""Replay a bounded recursive compiler decision on three distinct batches.

The measurements are local observations. Structural equivalence is checked
separately from empirical floating-point agreement and latency.
"""
from math import isfinite
from .blind_pairs import digest
from .causal_audit import verify_graph

ORDER = ("dense","common","live","synthesized")


def admit(reports):
    if len(reports)!=3 or len({digest(r["batch"]) for r in reports})!=3:
        raise ValueError("one calibration and two distinct validation batches required")
    base=reports[0]
    shape=base["shape"]
    # Reuse is specific to these model / hardware / fixture conditions.
    match=("shape","parameters","origin","seed","threads")
    if any(any(r[k]!=base[k] for k in match) for r in reports):
        raise ValueError("unmatched reports")
    sizes=[]
    for r in reports:
        if [v["plan"]["pass_name"] for v in r["records"]]!=list(ORDER):
            raise ValueError("missing compiler stage")
        sizes.append(len(r["records"][1]["plan"]["nodes"]))
        hashes=[]
        for v in r["records"]:
            verify_graph(r["batch"],v["plan"])
            if (len(v["ns"])!=shape["depth"]+1 or any(type(t) is not int or t<1 for t in v["ns"])
                    or v["compute_seconds"]!=sum(v["ns"])/1e9):
                raise ValueError("invalid timings")
            e,n=v["max_abs"],v["matching_tokens"]
            h=v["logit_sha256"]
            if (type(e) not in (int,float) or not isfinite(e) or e<0
                    or type(n) is not int or not 0<=n<=len(r["batch"])
                    or type(h) is not str or len(h)!=64 or any(c not in "0123456789abcdef" for c in h)
                    or v["qualified"]!=(e<=1e-4 and n==len(r["batch"]))):
                raise ValueError("invalid accuracy record")
            hashes.append(h)
        if r["records"][0]["max_abs"]!=0 or not r["records"][0]["qualified"]:
            raise ValueError("bad reference")
        if any((v["max_abs"]==0 and v["logit_sha256"]!=hashes[0])
               for v in r["records"]):
            # Zero-sign differences could change byte hashes. Conservatively
            # reject for bitwise admission.
            raise ValueError("exactness receipt mismatch")
    if len(set(sizes))!=1 or any(len(r["batch"])!=len(base["batch"]) or
                         len(r["batch"][0])!=len(base["batch"][0]) for r in reports):
        raise ValueError("use a matched overlap class")
    winner=0
    history=[]
    for trial in range(1,len(ORDER)):
        ratios=[sum(r["records"][winner]["ns"])/sum(r["records"][trial]["ns"]) for r in reports]
        quality=all(r["records"][trial]["qualified"] for r in reports)
        # Exact byte agreement for promotion in this experiment, even if a
        # synthesized real-arithmetic identity has a small FP rounding error.
        exact=all(r["records"][trial]["logit_sha256"]==r["records"][0]["logit_sha256"] for r in reports)
        passed=quality and exact and min(ratios)>=1.03
        history.append(dict(parent=ORDER[winner],candidate=ORDER[trial],
                            ratios=ratios,quality=quality,exact=exact,accepted=passed))
        if passed:
            winner=trial
    return dict(selected=ORDER[winner],prefix_nodes=sizes[0],history=history,
                reports=[digest(r) for r in reports])
