"""Model-assumption ablation on the same archived synthetic calibration records."""
import copy,json,statistics,sys
from fractions import Fraction as F
from pathlib import Path
from metrology.joint_interval import identify,verify
from metrology.benchmark_joint_interval import result_interval,width,ratio

def independent_drift(doc):
    """Allow separate reference slope/curvature; retain exact other constraints."""
    changed=copy.deepcopy(doc)
    for i,r in enumerate(changed["rows"]):
        c=r["coefficients"]
        if 24<=i<48:
            # One archive record consists of 24 sample rows, 24 reference
            # rows and the independent transfer uncertainty row.
            c.extend([c[4],c[5]])
            c[4]=c[5]="0"
        else:c.extend(["0","0"])
    changed["target"].extend(["0","0"])
    return changed

def altered_reference(doc):
    """A synthetic deliberately violated shared-drift assumption."""
    changed=copy.deepcopy(doc)
    for i in range(24,48):
        r=changed["rows"][i];delta=2*F(r["coefficients"][4])
        r["lower"]=str(F(r["lower"])+delta)
        r["upper"]=str(F(r["upper"])+delta)
    return changed

def run(archive):
    records=[];negative=[]
    for name in ("joint_reference","zero_joint"):
        panel=archive[name]
        for j,(r,c) in enumerate(zip(panel["records"],panel["certificates"],strict=True)):
            independent=independent_drift(c["input"]);out=identify(independent)
            assert verify(independent,out) and out["status"]=="bounded"
            shared=list(map(F,r["joint"]));separate=result_interval(out);inc=list(map(F,r["baseline"]))
            assert inc[0]<=separate[0]<=shared[0]<=F(r["truth"])<=shared[1]<=separate[1]<=inc[1]
            records.append({"seed":r["seed"],"shared":r["joint"],"separate":out["interval"],"incumbent":r["baseline"],
                            "additional_reduction":ratio(width(separate),width(shared)),
                            "independent_input":independent,"certificate":out})
            if name=="joint_reference" and j<12:
                bad=altered_reference(c["input"]);bado=identify(bad)
                assert verify(bad,bado) and bado["status"]=="inconsistent",(j,bado)
                flexible=independent_drift(bad);flexout=identify(flexible)
                assert verify(flexible,flexout) and flexout["status"]=="bounded"
                assert result_interval(flexout)==separate
                negative.append({"seed":r["seed"],"incompatible_input":bad,"farkas":bado,
                                 "flexible_input":flexible,"flexible_certificate":flexout})
    a=[r["additional_reduction"] for r in records]
    return {"shared_cases":len(a),"strictly_narrower_than_independent_sharp":sum(t>0 for t in a),
            "median_additional_reduction":statistics.median(a),
            "aggregate_additional_reduction":ratio(sum(width(list(map(F,r["separate"]))) for r in records),sum(width(list(map(F,r["shared"]))) for r in records)),
            "maximum_additional_reduction":max(a),"shared_drift_violation_controls_rejected":len(negative),
            "independent_drift_controls_recovered":len(negative),"records":records,"negative_receipts":negative}
if __name__=="__main__":
    r=run(json.loads(Path(sys.argv[1]).read_text()));Path(sys.argv[2]).write_text(json.dumps(r,indent=2))
    print(json.dumps({k:v for k,v in r.items() if k not in ("records","negative_receipts")},indent=2))
