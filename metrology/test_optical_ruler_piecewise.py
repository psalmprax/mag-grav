from fractions import Fraction as F
from itertools import combinations
from math import lcm
from random import Random
from unittest import TestCase
from metrology.optical_ruler_holdout import joint_endpoint_witness,seal
from metrology.optical_ruler_drift import joint_drift_witness
from metrology.optical_ruler_piecewise import piecewise_witness,evaluate_piecewise


def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def det4(a,b,c,d):
    return (a[0]*det3(b[1:],c[1:],d[1:])
            -a[1]*det3((b[0],b[2],b[3]),(c[0],c[2],c[3]),(d[0],d[2],d[3]))
            +a[2]*det3((b[0],b[1],b[3]),(c[0],c[1],c[3]),(d[0],d[1],d[3]))
            -a[3]*det3(b[:3],c[:3],d[:3]))


def vertex_oracle4(rows,u,D,J):
    """Independent 4D exact integer Cramer vertex enumeration.

    Clear each plane's denominators. Compare integer dot products with
    a common positive determinant; no clipping/elimination/model solver
    from the candidate is used. Because the feasible polytope is bounded,
    any nonempty feasible set, including degenerate faces, has a vertex.
    """
    bounds=(u,u,D,D)
    planes=[]
    for i,limit in enumerate(bounds):
        v=tuple(F(k==i) for k in range(4))
        planes.extend([(v,limit),(tuple(-x for x in v),limit)])
    planes.extend([((F(0),F(0),F(1),F(-1)),J),
                   ((F(0),F(0),F(-1),F(1)),J)])
    for t,tau,r in rows:
        v=(1-t,t,tau if tau<0 else F(0),tau if tau>0 else F(0))
        planes.extend([(v,r+u),(tuple(-x for x in v),u-r)])
    integer=[]
    for v,h in planes:
        a=tuple(map(F,v))+(F(h),)
        d=lcm(*(x.denominator for x in a))
        integer.append(tuple(int(x*d) for x in a))
    for group in combinations(integer,4):
        M=[r[:4] for r in group]
        den=det4(*M)
        if not den:
            continue
        p=[r[4] for r in group]
        nums=[det4(*(tuple(p[i] if k==j else M[i][k] for k in range(4)) for i in range(4)))
              for j in range(4)]
        if den<0:
            den=-den;nums=[-v for v in nums]
        if all(a*nums[0]+b*nums[1]+c*nums[2]+d*nums[3]<=h*den for a,b,c,d,h in integer):
            return tuple(F(n,den) for n in nums)
    return None


def fixture():
    p={"schema":"optical-ruler-piecewise-v3","data_scope":"synthetic",
       "training":[{"id":"A","reference_mm":"0","time_fraction":"0"},
                   {"id":"B","reference_mm":"10","time_fraction":"0"}],
       "holdout":[{"id":"C","reference_mm":"5","time_fraction":"-1"},
                  {"id":"D","reference_mm":"5","time_fraction":"0"},
                  {"id":"E","reference_mm":"5","time_fraction":"1"}],
       "reading_uncertainty_mm":"0","drift_bound_mm":"1/5",
       "slope_change_bound_mm":"3/10","max_residual_uncertainty_mm":"1"}
    r={"A":"0","B":"10","C":"103/20","D":"5","E":"103/20"}
    return p,r


def run(p,r):
    return evaluate_piecewise(p,seal(p),r,seal(r))


class OpticalRulerPiecewise(TestCase):
    def test_exact_oracle_4d(self):
        rng=Random(20270120)
        for i in range(120):
            u,D=F(rng.randrange(5),20),F(rng.randrange(6),20)
            J=D*F(rng.randrange(5),2)
            rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),
                   F(rng.randrange(-30,31),100))for _ in range(rng.randrange(2,5))]
            self.assertEqual(piecewise_witness(rows,u,D,J)is not None,
                             vertex_oracle4(rows,u,D,J)is not None,i)

    def test_exact_reduction_to_prior_models(self):
        rng=Random(20270121)
        for i in range(200):
            u,D=F(rng.randrange(5),20),F(rng.randrange(6),20)
            rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),
                   F(rng.randrange(-30,31),100))for _ in range(rng.randrange(2,6))]
            self.assertEqual(piecewise_witness(rows,u,D,0)is not None,
                             joint_drift_witness(rows,u,D)is not None,i)
            self.assertEqual(piecewise_witness(rows,u,0,0)is not None,
                             joint_endpoint_witness([(t,r)for t,_,r in rows],u)is not None,i)

    def test_exact_boundary_and_model_mismatch(self):
        t=F(1,2);D=F(1,5);J=F(3,10)
        rows=[(t,-1,F(3,20)),(t,0,0),(t,1,F(3,20))]
        self.assertEqual(piecewise_witness(rows,0,D,J),(F(0),F(0),F(-3,20),F(3,20)))
        self.assertIsNone(joint_drift_witness(rows,0,D))
        self.assertIsNone(piecewise_witness(rows[:-1]+[(t,1,F(3,20)+F(1,10**40))],0,D,J))
        # Non-affine curvature entirely within the same branch is forbidden.
        self.assertIsNone(piecewise_witness([(t,0,0),(t,F(1,2),0),(t,1,F(1,10))],0,1,1))
        # A nonzero time-zero intercept inconsistent with exact endpoints is refused.
        self.assertIsNone(piecewise_witness([(t,0,F(1,100)),(t,1,0)],0,1,1))

    def test_maximum_holdout_count(self):
        u,D,J=F(1,20),F(1,5),F(3,10)
        a,b,d0,d1=u,-u,-F(1,10),F(1,5)
        rows=[]
        for i in range(64):
            t=F(i+1,65);tau=F(2*i-63,63)
            r=(1-t)*a+t*b+tau*(d1 if tau>0 else d0)+(u if i%2 else -u)
            rows.append((t,tau,r))
        self.assertIsNotNone(piecewise_witness(rows,u,D,J))
        rows[-1]=(rows[-1][0],rows[-1][1],F(1))
        self.assertIsNone(piecewise_witness(rows,u,D,J))

    def test_sealed_plan_refusal_and_uncertainty(self):
        p,r=fixture()
        self.assertTrue(run(p,r)["shared_piecewise_feasible"])
        self.assertEqual(run(p,r)["decision"],"consistent_within_declared_assumptions")
        p["max_residual_uncertainty_mm"]="1/10"
        self.assertEqual(run(p,r)["decision"],"inconclusive_uncertainty")
        p,r=fixture();p["slope_change_bound_mm"]="29/100"
        self.assertEqual(run(p,r)["decision"],"falsified_piecewise_drift_model")
        p,r=fixture();p["slope_change_bound_mm"]="41/100"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture();p["data_scope"]="physical"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture();p["holdout"][0]["time_fraction"]="2"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture();sha=seal(p);p["slope_change_bound_mm"]="0"
        with self.assertRaises(ValueError):evaluate_piecewise(p,sha,r,seal(r))
        p,r=fixture();sha=seal(r);r["E"]="4"
        with self.assertRaises(ValueError):evaluate_piecewise(p,seal(p),r,sha)
        with self.assertRaises(ValueError):piecewise_witness([(F(1,2),0,0.)],0,1,1)
        with self.assertRaises(ValueError):piecewise_witness([(F(1,2),0,0)]*65,0,1,1)
