from copy import deepcopy
from fractions import Fraction as F
from random import Random
from unittest import TestCase, main

from metrology.force_contrast import LABELS, analyze


def fixture(d=F(3,4), signal=0, artifact=F(3,4), jitter=0, error=None):
    rows = []
    for i in range(24):
        s,p=LABELS[i]
        t=i+F(jitter if i==23 else 0)
        obs=4+3*t+t*t+11*s+100*p+(signal+artifact)*s*p
        obs += error[i] if error else 0
        rows.append(dict(slot=i,t=str(t),sample=s,phase=p,force_uN=str(obs),error_bound_uN="1/4"))
    return {"independent_artifact_bound_uN":str(d),"readings":rows}

class Contrast(TestCase):
    def test_equal_and_jitter(self):
        for drift in (F(0),F(1,5),F(3,5)):
            d=fixture(jitter=drift)
            a=analyze(d)
            self.assertEqual(a["interaction_uN"],"3/4")
            self.assertEqual(a["exact_moments"],["0"]*5+["1"])
            self.assertEqual(a["result"],"zero_not_excluded")
            naive=sum(F(row["force_uN"])*row["sample"]*row["phase"] for row in d["readings"])/24
            if drift: self.assertGreater(abs(naive-F(3,4)),F(1,3))
    def test_no_joint_force(self):
        self.assertEqual(analyze({"magnetization":[1,2],"temperature":[100,120]})["result"],"not_identified")
    def test_no_independent_bound(self):
        d=fixture(); del d["independent_artifact_bound_uN"]
        self.assertEqual(analyze(d)["result"],"not_identified")
    def test_signal(self):
        self.assertEqual(analyze(fixture(signal=3))["result"],"zero_excluded_under_supplied_bounds")
    def test_coverage(self):
        r=Random(51923)
        for _ in range(100):
            alpha=F(r.randrange(-12,13),4);g=F(r.randrange(-3,4),4)
            errors=[F(r.randrange(-4,5),16) for i in range(24)]
            a=analyze(fixture(signal=alpha,artifact=g,jitter=F(r.randrange(-9,10),10),error=errors))
            lo,hi=(F(x) for x in a["interval_uN"])
            self.assertLessEqual(lo,alpha); self.assertLessEqual(alpha,hi)
    def test_labels_and_time(self):
        a,b=fixture(),fixture()
        a["readings"][0]["phase"]*=-1;b["readings"][1]["t"]="0"
        for d in (a,b):
            with self.assertRaises(ValueError): analyze(d)
    def test_readout_bounds_achievable_for_contrast(self):
        d=fixture(jitter=F(1,5),signal=0)
        w=list(map(F,analyze(d)["weights"]))
        v=[F(1 if q>=0 else -1,4) for q in w]
        a=analyze(fixture(jitter=F(1,5),signal=0,error=v))
        self.assertEqual(F(a["interaction_uN"])-F(3,4),F(a["noise_halfwidth_uN"]))

if __name__=="__main__": main()
