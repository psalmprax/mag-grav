import copy, unittest, random
from fractions import Fraction as F
from metrology.model_union import analyze,verify_union

def rec(a,b,e, modes=(1,-1)):
    # x + sign*b = a, b independently observed. For each sign analytical
    # endpoints are a-sign*b +/- 2e, with no numerical solver needed.
    return {"target":[1,0],
            "observations":[{"lower":str(a-e),"upper":str(a+e)},{"lower":str(b-e),"upper":str(b+e)}],
            "models":[{"id":str(s),"coefficients":[[1,s],[0,1]]} for s in modes]}
class ModelUnionTest(unittest.TestCase):
    def assertChecked(self,d):
        out=analyze(d); self.assertTrue(verify_union(d,out)); return out
    def test_exact_disconnected_union(self):
        r=self.assertChecked(rec(F(0),F(2),F(1,10)))
        self.assertEqual(r["certified_components"],[["-11/5","-9/5"],["9/5","11/5"]])
        self.assertTrue(r["zero_excluded_under_declared_models"])
    def test_false_exclusion_from_wrong_model(self):
        d=rec(F(2),F(2),F(1,10),(-1,1))
        single=copy.deepcopy(d); single["models"]=single["models"][:1]
        self.assertTrue(self.assertChecked(single)["zero_excluded_under_declared_models"])
        self.assertFalse(self.assertChecked(d)["zero_excluded_under_declared_models"])
    def test_exact_panel(self):
        rng=random.Random(13717)
        for i in range(120):
            a=F(rng.randint(-6,6),4); b=F(rng.randint(-6,6),4); e=F(rng.randint(1,4),16)
            r=self.assertChecked(rec(a,b,e))
            lower,upper=sorted([(a-b-2*e,a-b+2*e),(a+b-2*e,a+b+2*e)])
            merged=[(lower[0],max(lower[1],upper[1]))] if upper[0]<=lower[1] else [lower,upper]
            self.assertEqual(r["certified_components"],[list(map(str,x)) for x in merged])
    def test_reject_inconsistent_and_no_vacuous_zero_claim(self):
        d=rec(F(2),F(2),F(0)); d["observations"].append(d["observations"][1].copy())
        for m in d["models"]: m["coefficients"].append([0,1])
        d["models"].append({"id":"bad","coefficients":[[1,0],[0,1],[0,-1]]})
        r=self.assertChecked(d); self.assertEqual(r["rejected_models"],["bad"])
        d["models"]=[d["models"][-1]]
        r=self.assertChecked(d); self.assertEqual(r["status"],"all_inconsistent")
        self.assertFalse(r["zero_excluded_under_declared_models"])
    def test_unidentified_model_prevents_exclusion(self):
        d=rec(F(2),F(2),F(0),(-1,)); d["models"].append({"id":"unknown","coefficients":[[0,1],[0,1]]})
        r=self.assertChecked(d); self.assertEqual(r["status"],"unresolved"); self.assertFalse(r["zero_excluded_under_declared_models"])
    def test_tampering(self):
        d=rec(F(2),F(2),F(0)); r=self.assertChecked(d)
        for key,value in [("models",r["models"][:1]),("certified_components",[["0","1"]]),("zero_excluded_under_declared_models",True)]:
            x=copy.deepcopy(r); x[key]=value; self.assertFalse(verify_union(d,x))
        x=copy.deepcopy(d); x["observations"][0]["upper"]="3";self.assertFalse(verify_union(x,r))
        x=copy.deepcopy(d); x["models"][0]["coefficients"][0]=[1,-1];self.assertFalse(verify_union(x,r))
    def test_invalid_records(self):
        d=rec(F(2),F(2),F(0)); d["models"][1]["id"]=d["models"][0]["id"]
        with self.assertRaises(ValueError): analyze(d)
