from fractions import Fraction as F
from itertools import combinations
from random import Random
from unittest import TestCase
from metrology.optical_ruler_holdout import joint_endpoint_witness, seal
from metrology.optical_ruler_drift import joint_drift_witness, evaluate_timed


def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def vertex_oracle(rows,u,D):
    """Independent 3D vertex enumeration, including degenerate bounded faces."""
    planes=[((F(1),F(0),F(0)),u),((F(-1),F(0),F(0)),u),
            ((F(0),F(1),F(0)),u),((F(0),F(-1),F(0)),u),
            ((F(0),F(0),F(1)),D),((F(0),F(0),F(-1)),D)]
    for t,tau,r in rows:
        a=(1-t,t,tau)
        planes.extend([(a,r+u),(tuple(-v for v in a),u-r)])
    for ((a,p),(b,q),(c,r)) in combinations(planes,3):
        den=det(a,b,c)
        if not den:
            continue
        x=tuple(det(tuple(p if k==j else a[k] for k in range(3)),
                    tuple(q if k==j else b[k] for k in range(3)),
                    tuple(r if k==j else c[k] for k in range(3)))/den
                for j in range(3))
        if all(sum(f*g for f,g in zip(v,x))<=h for v,h in planes):
            return x
    return None


def fixture():
    p={"schema":"optical-ruler-drift-v2","data_scope":"synthetic",
       "training":[{"id":"A","reference_mm":"0","time_fraction":"0"},
                   {"id":"B","reference_mm":"10","time_fraction":"0"}],
       "holdout":[{"id":"C","reference_mm":"5","time_fraction":"-1"},
                  {"id":"D","reference_mm":"5","time_fraction":"1"}],
       "reading_uncertainty_mm":"1/20","drift_bound_mm":"1/5",
       "max_residual_uncertainty_mm":"1"}
    r={"A":"0","B":"10","C":"24/5","D":"26/5"}
    return p,r


def run(plan,readings):
    return evaluate_timed(plan,seal(plan),readings,seal(readings))


class OpticalRulerDrift(TestCase):
    def test_exact_oracle_3d(self):
        rng=Random(20270102)
        for i in range(400):
            u,D=F(rng.randrange(5),20),F(rng.randrange(6),20)
            rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),
                   F(rng.randrange(-30,31),100)) for _ in range(rng.randrange(2,6))]
            cand=joint_drift_witness(rows,u,D)
            oracle=vertex_oracle(rows,u,D)
            self.assertEqual(cand is not None,oracle is not None,i)

    def test_zero_drift_equivalence_and_boundary(self):
        rng=Random(20270103)
        for i in range(200):
            u=F(rng.randrange(5),20)
            rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),
                   F(rng.randrange(-12,13),100)) for _ in range(rng.randrange(2,6))]
            old=joint_endpoint_witness([(t,r) for t,_,r in rows],u)
            new=joint_drift_witness(rows,u,0)
            self.assertEqual(old is not None,new is not None,i)
        self.assertEqual(joint_drift_witness([(F(1,2),F(-1),F(-1,5)),(F(1,2),1,F(1,5))],0,F(1,5)),
                         (F(0),F(0),F(1,5)))
        self.assertIsNone(joint_drift_witness([(F(1,2),1,F(1,5)+F(1,10**40))],0,F(1,5)))

    def test_maximum_holdout_count(self):
        # Distinct interpolation coordinates and times, exact boundary noise.
        u,D=F(1,20),F(1,5)
        rows=[]
        for i in range(64):
            t=F(i+1,65);tau=F(2*i-63,63)
            r=(1-t)*u-t*u+tau*D+(-u if i%2 else u)
            rows.append((t,tau,r))
        self.assertIsNotNone(joint_drift_witness(rows,u,D))
        rows[-1]=(rows[-1][0],rows[-1][1],F(1))
        self.assertIsNone(joint_drift_witness(rows,u,D))

    def test_sealed_timed_model(self):
        p,r=fixture()
        self.assertTrue(run(p,r)["shared_drift_feasible"])
        self.assertEqual(run(p,r)["decision"],"consistent_within_declared_assumptions")
        p["max_residual_uncertainty_mm"]="1/10"
        self.assertEqual(run(p,r)["decision"],"inconclusive_uncertainty")
        p,r=fixture()
        p["holdout"].append({"id":"E","reference_mm":"5","time_fraction":"0"});r["E"]="53/10"
        self.assertFalse(run(p,r)["shared_drift_feasible"])
        p,r=fixture();p["holdout"][0]["time_fraction"]="2"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture();p["data_scope"]="physical"
        with self.assertRaises(ValueError):run(p,r)
        p,r=fixture();sha=seal(p);p["drift_bound_mm"]="999"
        with self.assertRaises(ValueError):evaluate_timed(p,sha,r,seal(r))
        p,r=fixture();sha=seal(r);r["D"]="4"
        with self.assertRaises(ValueError):evaluate_timed(p,seal(p),r,sha)
        with self.assertRaises(ValueError):joint_drift_witness([(F(1,2),F(1,2),0.)],0,1)
        with self.assertRaises(ValueError):joint_drift_witness([(F(1,2),0,0)]*65,0,1)
