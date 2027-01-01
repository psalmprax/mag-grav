"""Generic numerical controls for exact certificate-only improvement."""
from copy import deepcopy
from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from metrology import scalable_ledger as ledger
from metrology.certificate_convergence import improve, minimize, independent_check
from metrology.test_scalable_ledger import record


class CertificateConvergenceTests(unittest.TestCase):
    def test_strict_improvement_and_plateau(self):
        r = record([(9,{0:1,1:1,2:1,3:1}),(2,{0:1})],[(0,1)]*4)
        b = ledger.analyze(r)
        a,t = improve(r,b)
        self.assertTrue(ledger.replay(r,a))
        self.assertEqual(t["models"][0]["before"],[13,5,41])
        self.assertEqual(t["models"][0]["after"],[4,2,18])
        self.assertTrue(t["models"][0]["plateau"])
        self.assertTrue(t["models"][0]["rounds"][0]["accepted"])
        self.assertFalse(t["models"][0]["rounds"][-1]["accepted"])
        self.assertEqual(improve(r,a)[0],a)
        self.assertEqual(b["models"][0]["intervals"],a["models"][0]["intervals"])

    def test_two_row_sub_tolerance_and_same_status(self):
        r = record([(4,{0:1,1:1,2:1}),(0,{0:1,1:1,2:1}),(Q(1,10**20),{0:1,1:1,2:1})],[(0,1)]*3)
        b = ledger.analyze(r)
        a,t = improve(r,b)
        self.assertTrue(ledger.replay(r,a))
        self.assertEqual(a["status"], b["status"])
        self.assertLess(t["models"][0]["after"],t["models"][0]["before"])

    def test_planted_null_and_boundary_controls(self):
        for rhs in (0,1,2):
            r = record([(rhs,{0:1,1:1}),(rhs,{0:1,1:1})],[(0,1)]*2)
            b = ledger.analyze(r)
            a,t = improve(r,b)
            self.assertEqual(a,b)
            self.assertEqual(a["models"][0]["status"],"consistent")
            self.assertTrue(ledger.replay(r,a))

    def test_dependency_can_remove_multiple_redundant_rows(self):
        bounds = [(Q(0),Q(1))]
        eq = [("a",{0:Q(1)},Q(2)),("b",{0:Q(2)},Q(4))]
        rows = ledger.inequalities(bounds,eq)
        # Exact conflicting certificate plus redundant cancelling pair.
        w = {0:Q(3),1:Q(1),3:Q(2)}
        self.assertTrue(independent_check(rows,w))
        p,t = minimize(bounds,eq,w)
        self.assertTrue(independent_check(rows,p))
        self.assertLess(t["after"],t["before"])

    def test_no_solver_in_improvement_and_no_forgery(self):
        r = record([(4,{0:1,1:1}),(2,{0:1})],[(0,1)]*2)
        b = ledger.analyze(r)
        with patch.object(ledger,"analyze",side_effect=AssertionError), patch.object(ledger,"lp_farkas",side_effect=AssertionError):
            a,t = improve(r,b)
            self.assertTrue(ledger.replay(r,a))
        bad=deepcopy(a)
        bad["models"][0]["certificate"]={}
        self.assertFalse(ledger.replay(r,bad))
        self.assertEqual(improve(r,bad)[1]["status"],"untouched_unresolved")

    def test_search_budget_does_not_claim_plateau(self):
        r = record([(4,{0:1,1:1}),(2,{0:1})],[(0,1)]*2)
        a,t = improve(r,pair_budget=0)
        self.assertFalse(t["models"][0]["plateau"])
        self.assertTrue(t["models"][0]["pair_search_truncated"])
        self.assertTrue(ledger.replay(r,a))

    def test_unresolved_retained(self):
        r = record([(1,{0:1})],[(0,1)])
        b = ledger.analyze(r)
        b["models"][0].update(status="abstain",certificate=None)
        b["status"]="unresolved"
        self.assertEqual(improve(r,b)[0],b)

    def test_union_status_and_source_digest_preserved(self):
        a=[(3,{0:1,1:1}),(2,{0:1})]
        r=record(a,[(0,1)]*2,alt=([(3,{0:3,1:3}),(2,{0:2} )],[(0,1)]*2))
        baseline=ledger.analyze(r)
        result,_=improve(r,baseline)
        self.assertTrue(ledger.replay(r,result))
        self.assertEqual(result["status"],baseline["status"])
        self.assertEqual(result["record_sha256"],baseline["record_sha256"])
        self.assertEqual(result["models"][1],baseline["models"][1])

if __name__ == "__main__":
    unittest.main()
