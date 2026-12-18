from random import Random
from unittest import TestCase
from scipy.optimize import linprog
from metrology.reference_transfer import solve,verify_witness,q

def row(v,e):
    return {"estimate":str(v),"hard_error_bound":str(e)}

def data(spec=("2","2"),ref=("2","2"),transfer="1/2"):
    return {"specimen":[row(v,"1/4") for v in spec],
            "reference":[row(v,"1/4") for v in ref],
            "shared_transfer_bound":transfer}

class Transfer(TestCase):
    def test_artifact_mimics_signal(self):
        d=data()
        a=solve(d)
        self.assertEqual(a["effect_interval"],["-1","1"])
        for w in a["endpoint_witnesses"]:self.assertTrue(verify_witness(d,w))
    def test_do_not_dilute_common_uncertainty(self):
        d=data(transfer="3/2")
        a=solve(d)
        for k in ("specimen","reference"):d[k]*=40
        self.assertEqual(solve(d),a)
        self.assertEqual(a["effect_interval"],["-2","2"])
    def test_fail_incompatible(self):
        self.assertEqual(solve(data(ref=(0,2)))["decision"],"incompatible_reference_channels")
        self.assertEqual(solve(data(spec=(0,2)))["decision"],"incompatible_specimen_channels")
    def test_requires_transfer(self):
        d=data();del d["shared_transfer_bound"]
        self.assertEqual(solve(d)["decision"],"effect_not_identified")
    def test_independent_lp(self):
        from fractions import Fraction as F
        r=Random(8823)
        for _ in range(120):
            a,b,c=[F(r.randrange(-12,13),4) for j in range(3)]
            d={"shared_transfer_bound":str(abs(c)+F(r.randrange(4),4))}
            P=[a+b,b+c];A=[];B=[]
            for j,k in enumerate(("specimen","reference")):
                d[k]=[]
                for _ in range(r.randrange(1,7)):
                    e=F(r.randrange(1,9),4)
                    y=P[j]+F(r.randrange(-4,5),4)*e
                    d[k].append(row(y,e))
                    x=(1,1,0) if j==0 else (0,1,1)
                    A.extend((x,tuple(-v for v in x)));B.extend((float(y+e),float(e-y)))
            D=float(q(d["shared_transfer_bound"]))
            lo,hi=[linprog((sign,0,0),A_ub=A,b_ub=B,bounds=[(None,None),(None,None),(-D,D)],method="highs") for sign in (1,-1)]
            self.assertTrue(lo.success and hi.success)
            o=solve(d)
            for x,y in zip(o["effect_interval"],(lo.fun,-hi.fun),strict=True):self.assertAlmostEqual(float(q(x)),y,places=9)
            for w in o["endpoint_witnesses"]:self.assertTrue(verify_witness(d,w))
