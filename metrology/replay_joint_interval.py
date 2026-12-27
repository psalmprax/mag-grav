"""Independent pure-rational replay of every archived benchmark certificate."""
from fractions import Fraction as F
import json
from pathlib import Path
from metrology.joint_interval import verify

def replay(document):
    checked=0;zero=0;strict=0
    for name in ("single_channel","joint_reference","zero_single","zero_joint"):
        panel=document[name]
        assert len(panel["records"])==len(panel["certificates"])==panel["cases"]
        for record,receipt in zip(panel["records"],panel["certificates"],strict=True):
            assert record["seed"]==receipt["seed"]
            cert=receipt["certificate"];assert verify(receipt["input"],cert)
            assert cert["status"]=="bounded" and cert["interval"]==record["joint"]
            lo,hi=map(F,cert["interval"]);base_l,base_h=map(F,record["baseline"]);truth=F(record["truth"])
            assert base_l<=lo<=truth<=hi<=base_h
            assert hi-lo>=F(2,5) # 1/5 shared hard bound was declared by this benchmark.
            strict+=hi-lo<base_h-base_l
            if truth==0:
                assert lo<=0<=hi;zero+=1
            checked+=1
    return {"verified_certificates":checked,"strictly_narrower":strict,"zero_controls_contained":zero}

def replay_ablation(document):
    n=0;negative=0
    base={r["seed"]:r for r in document["records"]}
    for r in document["records"]:
        assert verify(r["independent_input"],r["certificate"])
        assert r["certificate"]["status"]=="bounded" and r["certificate"]["interval"]==r["separate"]
        l,h=map(F,r["separate"]);sl,sh=map(F,r["shared"]);bl,bh=map(F,r["incumbent"])
        assert bl<=l<=sl<=sh<=h<=bh
        n+=1
    for r in document["negative_receipts"]:
        assert r["farkas"]["status"]=="inconsistent" and verify(r["incompatible_input"],r["farkas"])
        assert verify(r["flexible_input"],r["flexible_certificate"])
        assert r["flexible_certificate"]["interval"]==base[r["seed"]]["separate"]
        negative+=1
    return {"independent_sharp_ablation_certificates":n,"shared_drift_violation_certificates":negative,
            "flexible_recovery_certificates":negative}

if __name__=="__main__":
    import sys
    result=replay(json.loads(Path(sys.argv[1]).read_text()))
    if len(sys.argv)>2:result.update(replay_ablation(json.loads(Path(sys.argv[2]).read_text())))
    print(json.dumps(result,indent=2))
