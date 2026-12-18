"""Evaluate planned replicate intervals; no automatic claim of a physical effect."""
from fractions import Fraction as F
import hashlib
import json
import re
from metrology.force_contrast import exact
from metrology.certified_minimax import analyze_certified

_HEX = re.compile(r"[0-9a-f]{64}")
_ID = re.compile(r"[A-Za-z0-9_-]{1,48}")

def seal(plan):
    return hashlib.sha256(json.dumps(plan,sort_keys=True,ensure_ascii=True,separators=(",",":")).encode()).hexdigest()

def evaluate(plan, expected_sha, runs):
    if not isinstance(expected_sha,str) or not _HEX.fullmatch(expected_sha) or seal(plan)!=expected_sha:
        raise ValueError("plan differs from the predeclared SHA256")
    if plan.get("schema")!="force-replication-v1":
        raise ValueError("unsupported experiment plan")
    ids=plan.get("run_ids",[])
    if type(ids) is not list or not 2<=len(ids)<=8 or not all(type(k) is str and _ID.fullmatch(k) for k in ids) or len(set(ids))!=len(ids):
        raise ValueError("2–8 unique planned run IDs required")
    if type(runs) is not dict or set(ids)!=set(runs):
        return {"decision":"incomplete_or_unplanned_runs"}
    minimum=exact(plan["minimum_effect_uN"]);control_max=exact(plan["control_acceptance_uN"])
    if minimum<=0 or control_max<=0:
        raise ValueError("minimum effect and control tolerance must be positive")
    bounds=plan["bound_by_run"]; receipt=plan["calibration_digest_by_run"]
    if set(bounds)!=set(ids) or set(receipt)!=set(ids):
        raise ValueError("plan must bind each run's calibration")
    if any(type(receipt[k]) is not str or not _HEX.fullmatch(receipt[k]) for k in ids):
        raise ValueError("calibration digest must be SHA256")
    # Same calibration standard may be used, but the same receipt cannot stand
    # in for independent per-run calibration evidence.
    if len(set(receipt.values()))!=len(ids):
        return {"decision":"distinct_run_calibration_missing"}
    scientific=[];controls=[]
    seen=set()
    for k in ids:
        rec=runs[k]; b=exact(bounds[k])
        if b<0:raise ValueError("predeclared artifact bounds must be nonnegative")
        if rec.get("calibration_digest")!=receipt[k]:
            return {"decision":"calibration_receipt_mismatch","run":k}
        for field,out in (("control",controls),("specimen",scientific)):
            data=rec[field]
            if exact(data.get("independent_artifact_bound_uN","-1"))!=b:
                return {"decision":"artifact_bound_mismatch","run":k,"channel":field}
            readout_digest=seal(data["readings"])
            if readout_digest in seen:
                return {"decision":"duplicate_readout","run":k,"channel":field}
            seen.add(readout_digest)
            a=analyze_certified(data)
            if "interval_uN" not in a:
                return {"decision":"missing_force_evidence","run":k,"channel":field}
            l,h=map(F,a["interval_uN"]);out.append((l,h))
    if any(not (a<=0<=b and -control_max<=a<=b<=control_max) for a,b in controls):
        return {"decision":"negative_control_failed"}
    lo=max(a for a,_ in scientific);hi=min(b for _,b in scientific)
    if lo>hi:
        return {"decision":"replicas_incompatible"}
    # Both runs, not merely their intersection, must support either conclusion.
    narrow=all(-minimum<a<=b<minimum for a,b in scientific)
    sign=1 if all(a>0 for a,b in scientific) else -1 if all(b<0 for a,b in scientific) else 0
    return {"decision":"analyzed_under_assumptions","both_exclude_claimed_magnitude":narrow,
            "replicated_direction":sign,
            "overlap_uN":[str(lo),str(hi)],
            "per_run_uN":{k:list(map(str,pair)) for k,pair in zip(ids,scientific,strict=True)}}

if __name__=="__main__":
    from argparse import ArgumentParser
    from pathlib import Path
    p=ArgumentParser()
    p.add_argument("plan",type=Path)
    p.add_argument("runs",type=Path)
    p.add_argument("--expected-plan-sha256",required=True)
    a=p.parse_args()
    print(json.dumps(evaluate(json.loads(a.plan.read_text()),a.expected_plan_sha256,
                              json.loads(a.runs.read_text())),indent=2))
