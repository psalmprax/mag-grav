"""Reproduce the finite generic affine-ledger proof optimization benchmark."""
from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import random
from time import perf_counter

from metrology import scalable_ledger as ledger
from metrology.certificate_convergence import improve
from metrology.test_ledger_reconciliation import vertex_oracle_2d
from metrology.test_scalable_ledger import record

BASELINE_COMMIT = "b48a39211219db8868259982551f63c4a7668950"
SEED = 883007


def fixtures():
    rng = random.Random(SEED)
    for i in range(120):
        # General 2D reference oracle, independent exact determinant enumeration.
        bounds = [(-2,2)]*2
        x,y = Q(rng.randint(-6,6),3),Q(rng.randint(-6,6),3)
        rows=[]
        for j in range(2+i%4):
            a,b = rng.choice((-4,-3,-2,-1,1,2,3,4)),rng.choice((-4,-3,-2,-1,1,2,3,4))
            rhs = a*x+b*y + (Q(1,7) if i%2 and j==0 else 0)
            rows.append((rhs,{0:a,1:b}))
        truth = vertex_oracle_2d([(-rhs,(a[0],a[1])) for rhs,a in rows],bounds)
        yield "general_2d", record(rows,bounds), truth
    for i in range(96):
        # Directed stress: dense first impossible row, followed by sparse
        # certificate opportunity; fresh coefficients and intervals.
        n = 4+i%29
        bounds = [(-1,1)]*n
        a={j:Q(rng.choice((-7,-3,-1,1,3,7)),rng.randint(1,5)) for j in range(n)}
        delta=Q(1,10**(8+i%25))
        high=sum((abs(v) for v in a.values()),Q(0))
        if i%3==0:
            s={rng.randrange(n):Q(1)}
            rows=[(high+delta,a),(1+delta,s)]
            truth=False
        elif i%3==1:
            rows=[(high+delta,a), (high,a)]
            truth=False
        else:
            x=[Q(1 if v>0 else -1) for v in a.values()]
            s={rng.randrange(n):Q(1)}
            rows=[(high,a),(sum(s[j]*x[j] for j in s),s)]
            truth=True
        yield "directed_dense", record(rows,bounds), truth
    for i in range(48):
        # Scale beyond toy cases: independent planted witness or explicit
        # impossible equality pair; sparse ring of generic constraints.
        n=(16,32,64,128,256)[i%5]
        bounds=[(-1,1)]*n
        x=[Q(rng.randint(-2,2),3) for _ in range(n)]
        rows=[(x[j]+2*x[(j+1)%n],{j:1,(j+1)%n:2}) for j in range(n)]
        if i%2:
            rhs,a=rows[rng.randrange(n)]
            rows.append((rhs+Q(1,11),dict(a)))
        yield "sparse_large", record(rows,bounds), i%2==0


def run():
    totals={}
    cases=[]
    input_hash=hashlib.sha256()
    for cohort,r,truth in fixtures():
        input_hash.update(ledger.digest(r).encode())
        t=perf_counter(); baseline=ledger.analyze(r); baseline_time=perf_counter()-t
        t=perf_counter(); output,receipt=improve(r,baseline); added_time=perf_counter()-t
        expected="some_declared_model_consistent" if truth else "all_declared_models_inconsistent"
        assert baseline["status"]==expected==output["status"]
        assert ledger.replay(r,baseline) and ledger.replay(r,output)
        assert all({k:v for k,v in a.items() if k!="certificate"}=={k:v for k,v in b.items() if k!="certificate"} for a,b in zip(baseline["models"],output["models"]))
        g=totals.setdefault(cohort,{"cases":0,"consistent":0,"inconsistent":0,"improved":0,
            "plateaus":0,"work_before":0,"work_after":0,"bytes_before":0,"bytes_after":0,
            "accepted":0,"rounds":0,"candidate_checks":0,"forgeries_rejected":0,
            "baseline_seconds":0.0,"added_seconds":0.0})
        g["cases"]+=1
        g["consistent"]+=int(truth);g["inconsistent"]+=int(not truth)
        g["baseline_seconds"]+=baseline_time;g["added_seconds"]+=added_time
        bad=deepcopy(output)
        bad["models"][0]["certificate"]={}
        assert not ledger.replay(r,bad)
        g["forgeries_rejected"]+=1
        for model in receipt["models"]:
            if "rounds" not in model:
                continue
            g["improved"]+=int(model["after"]<model["before"])
            g["plateaus"]+=int(model["plateau"])
            g["work_before"]+=model["before"][0];g["work_after"]+=model["after"][0]
            g["bytes_before"]+=model["before"][2];g["bytes_after"]+=model["after"][2]
            g["accepted"]+=sum(x["accepted"] for x in model["rounds"]);g["rounds"]+=len(model["rounds"])
            g["candidate_checks"]+=sum(x["candidate_count"] for x in model["rounds"])
        cases.append({"cohort":cohort,"expected_consistent":truth,"record_sha256":ledger.digest(r),
                      "independent_exact_replay":True,"forgery_rejected":True,**receipt})
    return {"scope":"synthetic generic affine-ledger certificates only","baseline_commit":BASELINE_COMMIT,
            "seed":SEED,"frozen_panel_sha256":input_hash.hexdigest(),
            "objective":["exact replay coefficient/RHS products","nonzero certificate weights","canonical certificate JSON bytes"],
            "limitations":["No physical results. No changes to bounds, decisions or coverage.",
                           "Directed cohort deliberately exercises dense-to-sparse contradictions; report separately.",
                           "Extra search time is not a replay time speedup. Work is deterministic product counts, not measured energy.",
                           "Finite neighbourhood; no global minimality, optimality or change to unresolved decisions."],
            "cohorts":totals,"cases":cases}


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    result=run()
    if args.out:
        args.out.write_text(json.dumps(result,separators=(",",":"),sort_keys=True)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="cases"},indent=2))
