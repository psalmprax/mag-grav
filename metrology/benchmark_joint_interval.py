"""Fixed-seed synthetic generic calibration benchmark against stage metrology."""
from fractions import Fraction as F
import random,json,time,statistics
from pathlib import Path
from metrology.force_contrast import LABELS
from metrology.certified_minimax import analyze_certified
from metrology.reference_transfer import solve as transfer_solve,verify_witness
from metrology.joint_interval import identify,verify

def row(coeff, y, error):
    return {"coefficients":list(map(str,coeff)),"lower":str(y-error),"upper":str(y+error)}

def unit(i,n):
    return [int(j==i) for j in range(n)]

def result_interval(r):
    return list(map(F,r["interval"]))

def width(r):
    return r[1]-r[0]

def within(target, interval):
    return interval[0]<=target<=interval[1]

def ratio(a,b):
    return float(1-b/a) if a else 0.

def record(seed, paired, zero=False):
    rng=random.Random(seed)
    q=lambda lo,hi,d: F(rng.randint(lo,hi),d)
    d=F(1,5)
    theta=q(-8,8,2)
    if zero:theta=F(0)
    beta=q(-4,4,20) if not paired else q(-20,20,10)
    transfer=q(-4,4,20)
    a0,a1,a2=q(-20,20,5),q(-10,10,10),q(-6,6,100)
    s0,p0,s1,p1,offset=[q(-10,10,10) for _ in range(5)]
    # Independent recurrence verifies the polynomial and each cumulative
    # displacement identity exactly at the irregular fixture timestamps.
    direct_checks=0; telescope_checks=0
    var=11 if paired else 7
    rows=[];sample=[];ref=[]
    channels=2 if paired else 1
    for ch in range(channels):
        previous=F(0);prev_d=a0;slope=a1;sum_change=F(0)
        for i in range(24):
            t=F(i)+q(0,4,10)+F(ch,5)
            h=t-previous;change=slope*h+a2*h*h
            recursive=prev_d+change;direct=a0+a1*t+a2*t*t
            assert recursive==direct;direct_checks+=1
            sum_change+=change;assert a0+sum_change==direct;telescope_checks+=1
            previous=t;prev_d=recursive;slope+=2*a2*h
            s,p=LABELS[i];sp=s*p
            if ch==0:
                truth=direct+s*s0+p*p0+sp*(theta+beta)
                coeff=([sp,sp,0,1,t,t*t,s,p,0,0,0] if paired
                    else [sp,sp,1,t,t*t,s,p])
            else:
                truth=direct+offset+s*s1+p*p1+sp*(beta+transfer)
                coeff=[0,sp,sp,1,t,t*t,0,0,1,s,p]
            error=q(2,12,20)
            noise=error*q(-10,10,10)
            y=truth+noise
            rows.append(row(coeff,y,error))
            base=dict(slot=i,sample=s,phase=p,t=str(t),force_uN=str(y),error_bound_uN=str(error))
            (sample if ch==0 else ref).append(base)
    uncertainty_index=2 if paired else 1
    rows.append(row(unit(uncertainty_index,var),F(0),d))
    document={"rows":rows,"target":unit(0,var)}
    base_s=dict(readings=sample,independent_artifact_bound_uN="0" if paired else str(d))
    b0=analyze_certified(base_s)
    i0=list(map(F,b0["interval_uN"]))
    if paired:
        b1=analyze_certified(dict(readings=ref,independent_artifact_bound_uN="0"))
        i1=list(map(F,b1["interval_uN"]))
        def slab(i):
            return {"estimate":str((i[0]+i[1])/2),"hard_error_bound":str(width(i)/2)}
        td={"specimen":[slab(i0)],"reference":[slab(i1)],"shared_transfer_bound":str(d)}
        baseline=transfer_solve(td);assert all(verify_witness(td,w) for w in baseline["endpoint_witnesses"])
        incumbent=list(map(F,baseline["effect_interval"]))
        baseline_kind=[b0["weighting"],b1["weighting"]]
    else:
        incumbent=i0;baseline_kind=[b0["weighting"]]
    new=identify(document);assert verify(document,new) and new["status"]=="bounded",(seed,new)
    current=result_interval(new)
    assert within(theta,incumbent) and within(theta,current),(seed,theta,incumbent,current)
    assert incumbent[0]<=current[0]<=current[1]<=incumbent[1],(seed,incumbent,current)
    assert width(current)>=2*d, "shared transfer ambiguity must not be averaged away"
    return {"seed":seed,"truth":str(theta),"baseline":list(map(str,incumbent)),
            "joint":list(map(str,current)), "width_reduction":ratio(width(incumbent),width(current)),
            "baseline_methods":baseline_kind,"exact_recurrence_checks":direct_checks,
            "exact_telescoping_checks":telescope_checks},document,new

def panel(paired,seeds,zero=False):
    records=[];certificates=[];first=None;start=time.perf_counter()
    for seed in seeds:
        r,d,c=record(seed,paired,zero);records.append(r)
        receipt={"seed":seed,"input":d,"certificate":c};certificates.append(receipt)
        if first is None:first={"record":r,"input":d,"certificate":c}
    ratios=[r["width_reduction"] for r in records]
    return {"cases":len(records),"strictly_narrower":sum(x>0 for x in ratios),
            "ties":sum(x==0 for x in ratios),"median_width_reduction":statistics.median(ratios),
            "maximum_width_reduction":max(ratios),"minimum_width_reduction":min(ratios),
            "aggregate_width_reduction":ratio(sum(width(list(map(F,r["baseline"]))) for r in records),sum(width(list(map(F,r["joint"]))) for r in records)),
            "baseline_excludes_zero":sum(not within(0,list(map(F,r["baseline"]))) for r in records),
            "joint_excludes_zero":sum(not within(0,list(map(F,r["joint"]))) for r in records),
            "zero_truth_cases":sum(F(r["truth"])==0 for r in records),
            "zero_truth_exclusions":sum(F(r["truth"])==0 and not within(0,list(map(F,r["joint"]))) for r in records),
            "baseline_minimax_certificates":sum(m=="certified_minimax_linear" for r in records for m in r["baseline_methods"]),
            "baseline_contrast_calls":sum(len(r["baseline_methods"]) for r in records),
            "exact_recurrence_checks":sum(r["exact_recurrence_checks"] for r in records),
            "exact_telescoping_checks":sum(r["exact_telescoping_checks"] for r in records),
            "elapsed_seconds":time.perf_counter()-start,"records":records,"certificates":certificates,"replay_example":first}

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--count",type=int,default=120);p.add_argument("--zero-count",type=int,default=40);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    o={"purpose":"synthetic generic calibration readouts; normalized units only; no physical effect claims",
       "single_channel":panel(False,range(18000,18000+a.count)),
       "joint_reference":panel(True,range(19000,19000+a.count)),
       "zero_single":panel(False,range(20000,20000+a.zero_count),True),
       "zero_joint":panel(True,range(21000,21000+a.zero_count),True)}
    a.out.write_text(json.dumps(o,indent=2))
    print(json.dumps({k:{a:b for a,b in v.items() if a not in ("records","certificates","replay_example")} for k,v in o.items() if isinstance(v,dict)},indent=2))
