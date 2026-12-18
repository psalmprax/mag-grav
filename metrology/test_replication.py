from fractions import Fraction as F
from metrology.test_forces import fixture
from metrology.replication import evaluate,seal
from unittest import TestCase

def record(signal=0,push=0,jitter=0):
    return fixture(d=F(1,4),signal=signal,artifact=push,jitter=jitter)

def group(sig1=0,sig2=0,control2=0):
    p={"schema":"force-replication-v1","run_ids":["A","B"],
       "minimum_effect_uN":"1","control_acceptance_uN":"3/4",
       "bound_by_run":{"A":"1/4","B":"1/4"},
       "calibration_digest_by_run":{"A":"a"*64,"B":"b"*64}}
    r={"A":{"calibration_digest":"a"*64,"control":record(jitter=F(1,10)),
            "specimen":record(signal=sig1,jitter=F(2,10))},
       "B":{"calibration_digest":"b"*64,"control":record(signal=control2,jitter=F(3,10)),
            "specimen":record(signal=sig2,jitter=F(4,10))}}
    return p,r

class Replication(TestCase):
    def test_informative_null(self):
        p,r=group()
        a=evaluate(p,seal(p),r)
        self.assertTrue(a["both_exclude_claimed_magnitude"])
        self.assertEqual(a["replicated_direction"],0)
    def test_small_but_nonzero(self):
        p,r=group(F(3,2),F(3,2))
        a=evaluate(p,seal(p),r)
        self.assertFalse(a["both_exclude_claimed_magnitude"])
        self.assertEqual(a["replicated_direction"],1)
    def test_overlap_cannot_replace_replication(self):
        p,r=group(F(3,4),F(-1,5))
        a=evaluate(p,seal(p),r)
        self.assertEqual(a["replicated_direction"],0)
        self.assertFalse(a["both_exclude_claimed_magnitude"])
    def test_incompatible(self):
        p,r=group(-2,2)
        self.assertEqual(evaluate(p,seal(p),r)["decision"],"replicas_incompatible")
    def test_control_failure(self):
        p,r=group(0,0,control2=4)
        self.assertEqual(evaluate(p,seal(p),r)["decision"],"negative_control_failed")
    def test_bad_receipt_or_changed_bound(self):
        p,r=group()
        r["B"]["calibration_digest"]="c"*64
        self.assertEqual(evaluate(p,seal(p),r)["decision"],"calibration_receipt_mismatch")
        p,r=group()
        r["B"]["specimen"]["independent_artifact_bound_uN"]="0"
        self.assertEqual(evaluate(p,seal(p),r)["decision"],"artifact_bound_mismatch")
    def test_duplicates(self):
        p,r=group()
        r["B"]["specimen"]=r["A"]["specimen"]
        self.assertEqual(evaluate(p,seal(p),r)["decision"],"duplicate_readout")
    def test_incomplete_or_tampered(self):
        p,r=group();digest=seal(p)
        self.assertEqual(evaluate(p,digest,{"A":r["A"]})["decision"],"incomplete_or_unplanned_runs")
        p["minimum_effect_uN"]="2"
        with self.assertRaises(ValueError):evaluate(p,digest,r)
