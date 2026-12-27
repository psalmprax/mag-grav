"""Fixed synthetic model-ambiguity panel and certificate archive."""
import json, random
from fractions import Fraction as F
from metrology.model_union import analyze,verify_union

def run():
    rng=random.Random(74192); rows=[]
    for i in range(120):
        # Deliberately balanced zero controls and nonzero contrasts.
        true=F(0) if i<60 else F(rng.choice([-3,-2,-1,1,2,3]),4)
        b=F(rng.randint(1,12),8); e=F(rng.randint(1,3),32)
        sign=rng.choice([-1,1]); a=true+sign*b
        record={"target":[1,0],"observations":[{"lower":str(a-e),"upper":str(a+e)},{"lower":str(b-e),"upper":str(b+e)}],
                "models":[{"id":"positive","coefficients":[[1,1],[0,1]]},{"id":"negative","coefficients":[[1,-1],[0,1]]}]}
        # Frozen naive policy uses positive model, not picked by answer.
        single={**record,"models":record["models"][:1]}
        result=analyze(record); baseline=analyze(single)
        assert verify_union(record,result) and verify_union(single,baseline)
        covered=lambda z: any(F(lo)<=true<=F(hi) for lo,hi in z["certified_components"])
        assert covered(result)
        rows.append({"truth":str(true),"truth_sign":sign,"record":record,"result":result,"baseline":baseline,
                     "union_covers_truth":covered(result),"baseline_covers_truth":covered(baseline)})
    zeros=rows[:60]; nonzero=rows[60:]
    return {"case_count":len(rows),"independent_certificate_replays":2*len(rows),
            "union_truth_coverage":sum(r["union_covers_truth"] for r in rows),
            "single_model_truth_coverage":sum(r["baseline_covers_truth"] for r in rows),
            "zero_controls":len(zeros),
            "union_zero_false_exclusions":sum(r["result"]["zero_excluded_under_declared_models"] for r in zeros),
            "single_model_zero_false_exclusions":sum(r["baseline"]["zero_excluded_under_declared_models"] for r in zeros),
            "nonzero_controls":len(nonzero),
            "union_nonzero_exclusions":sum(r["result"]["zero_excluded_under_declared_models"] for r in nonzero),
            "single_model_nonzero_exclusions":sum(r["baseline"]["zero_excluded_under_declared_models"] for r in nonzero),
            "disconnected_intervals":sum(len(r["result"]["certified_components"])>1 for r in rows),"records":rows}

if __name__=="__main__": print(json.dumps(run(),indent=2))
