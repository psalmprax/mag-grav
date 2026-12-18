from random import Random
from unittest import TestCase
from scipy.optimize import linprog
from fractions import Fraction as F
from metrology.paired_budget import analyze,budget,q

def row(m,r,em,er):
    return {"specimen":str(m),"reference":str(r),
            "specimen_bound":str(em),"reference_bound":str(er)}

class Paired(TestCase):
    def test_bias_differs(self):
        d={"transfer_bound":"1/4","blocks":[row(8,7,"1/4","1/4"),row(-4,-5,"1/4","1/4")]}
        self.assertEqual(analyze(d)["effect_interval"],["1/4","7/4"])
    def test_systematic_floor(self):
        d={"transfer_bound":"1/2","minimum_meaningful_effect":"1",
           "blocks":[row(0,0,"0","0")]*200}
        a=budget(d);self.assertEqual(a["decision"],"not_guaranteed")
        self.assertTrue(a["transfer_alone_prevents_guarantee"])
        self.assertEqual(a["worst_case_distance_from_truth"],"1")
    def test_go_no_go(self):
        d={"transfer_bound":"1/4","minimum_meaningful_effect":"1",
           "blocks":[row(0,0,"1/10","1/10"),row(0,0,"1/5","1/5")]}
        self.assertEqual(budget(d)["decision"],"guaranteed_at_declared_effect")
        d["transfer_bound"]="3/10"
        self.assertEqual(budget(d)["decision"],"not_guaranteed")
    def test_independent_lp(self):
        r=Random(519234)
        for _ in range(120):
            n=r.randrange(1,8)
            truth=F(r.randrange(-12,13),4);transfer=F(r.randrange(-8,9),16)
            d=abs(transfer)+F(r.randrange(4),4)
            rows=[];mat=[];rhs=[]
            for j in range(n):
                b=F(r.randrange(-8,9),2);e=F(r.randrange(1,8),8);f=F(r.randrange(1,8),8)
                m=truth+b+e*F(r.randrange(-4,5),4);z=b+transfer+f*F(r.randrange(-4,5),4)
                rows.append(row(m,z,e,f))
                specimen=[1,0]+[int(i==j) for i in range(n)]
                reference=[0,1]+[int(i==j) for i in range(n)]
                for v,middle,err in ((specimen,m,e),(reference,z,f)):
                    mat += [v,[-k for k in v]];rhs += [float(middle+err),float(err-middle)]
            l,h=[linprog([sign]+[0]*(n+1),A_ub=mat,b_ub=rhs,
                         bounds=[(None,None),(-float(d),float(d))]+[(None,None)]*n,
                         method="highs") for sign in (1,-1)]
            self.assertTrue(l.success and h.success)
            a=analyze({"transfer_bound":str(d),"blocks":rows})
            for got,want in zip(a["effect_interval"],(l.fun,-h.fun),strict=True):
                self.assertAlmostEqual(float(q(got)),want,places=9)
    def test_reject_decisive_artifact(self):
        d={"transfer_bound":"0","blocks":[row(8,7,"1/4","1/4"),row(-4,-1,"1/4","1/4")]}
        self.assertEqual(analyze(d)["decision"],"inconsistent_paired_blocks")
