from fractions import Fraction as F
from itertools import product
from random import Random
from unittest import TestCase
from metrology.optical_ruler_holdout import evaluate, seal, joint_endpoint_witness

def fixture(u="1/20", tolerance="1/4"):
    p = {"schema": "optical-ruler-holdout-v1", "data_scope":"synthetic",
         "training": [{"id":"A","reference_mm":"0"}, {"id":"B","reference_mm":"10"}],
         "holdout": [{"id":"C","reference_mm":"2"}, {"id":"D","reference_mm":"8"}],
         "reading_uncertainty_mm":u, "max_residual_uncertainty_mm":tolerance}
    r = {"A":"1/10","B":"101/10","C":"21/10","D":"81/10"}
    return p,r

def run(p,r):
    return evaluate(p,seal(p),r,seal(r))

class OpticalRulerHoldout(TestCase):
    def test_exact_oracle_corner_enumeration(self):
        rng=Random(70831)
        count=0
        for _ in range(500):
            p,r=fixture(str(F(rng.randrange(0,20),100)))
            for key, x in zip(r,(0,10,2,8)):
                r[key]=str(F(3*x,2)+F(rng.randrange(-100,101),100))
            result=run(p,r)
            u=F(p["reading_uncertainty_mm"])
            for c,x in zip(result["checks"],(2,8)):
                vals=[]
                # Independent affine solve via both endpoints and every uncertainty corner.
                for a,b,o in product((-u,u), repeat=3):
                    y0,y1,y=F(r["A"])+a,F(r["B"])+b,F(r[c["id"]])+o
                    slope=(y1-y0)/10
                    vals.append(y-(slope*x+y0))
                self.assertEqual(list(map(F,c["residual_interval_mm"])),[min(vals),max(vals)])
                count+=1
        self.assertEqual(count,1000)

    def test_nominal_and_controls(self):
        p,r=fixture()
        self.assertEqual(run(p,r)["decision"],"consistent_within_declared_assumptions")
        r["C"]="5"
        self.assertEqual(run(p,r)["decision"],"falsified_affine_model")
        p,r=fixture("1", "1/4")
        self.assertEqual(run(p,r)["decision"],"inconclusive_uncertainty")
        p,r=fixture()
        r["D"]="79/10"
        self.assertEqual(run(p,r)["decision"],"falsified_affine_model")

    def test_joint_falsification_independent_oracle(self):
        # Individually possible residuals require mutually inconsistent
        # shared endpoints. A pairwise interval checker wrongly admits them.
        p,r=fixture()
        r["C"]="219/100"
        r["D"]="801/100"
        result=run(p,r)
        self.assertTrue(all(c["consistent"] for c in result["checks"]))
        self.assertFalse(result["shared_endpoint_feasible"])
        self.assertEqual(result["decision"],"falsified_affine_model")
        # Independent vertex enumeration of the intersection of all exact
        # half-planes, including the closed calibration box.
        rng=Random(70832)
        from itertools import combinations
        for i in range(600):
            u=F(rng.randrange(5),20)
            constraints=[(F(rng.randrange(1,10),10),F(rng.randrange(-12,13),100))
                         for _ in range(rng.randrange(2,7))]
            rows=[(F(1),F(0),u),(F(-1),F(0),u),(F(0),F(1),u),(F(0),F(-1),u)]
            for t,residual in constraints:
                rows.extend([(1-t,t,residual+u),(t-1,-t,u-residual)])
            points=[]
            for (a,b,c),(d,e,f) in combinations(rows,2):
                det=a*e-b*d
                if det:
                    x,y=(c*e-b*f)/det,(a*f-c*d)/det
                    if all(j*x+k*y<=m for j,k,m in rows):
                        points.append((x,y))
            witness=joint_endpoint_witness(constraints,u)
            self.assertEqual(witness is not None, bool(points), i)
            if witness is not None:
                self.assertTrue(all(a*witness[0]+b*witness[1]<=c for a,b,c in rows))

    def test_tampering(self):
        p,r=fixture()
        a,b=seal(p),seal(r)
        r["D"]="4"
        with self.assertRaises(ValueError):evaluate(p,a,r,b)
        p,r=fixture()
        p["max_residual_uncertainty_mm"]="100"
        with self.assertRaises(ValueError):evaluate(p,a,r,b)
        p,r=fixture()
        del r["D"]
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture()
        p["holdout"][0]["id"]="A"
        del r["C"]
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture()
        p["holdout"][0]["reference_mm"]="11"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture()
        p["reading_uncertainty_mm"]=-1
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture()
        r["A"]=0.1
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture()
        p["data_scope"]="physical"
        with self.assertRaises(ValueError):run(p,r)
