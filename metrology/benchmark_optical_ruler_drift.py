"""Fresh preregistered synthetic calibration controls; not physical data."""
import json,time
from pathlib import Path
from argparse import ArgumentParser
from fractions import Fraction as F
from random import Random
from collections import defaultdict
from .optical_ruler_holdout import joint_endpoint_witness
from .optical_ruler_drift import joint_drift_witness
from .test_optical_ruler_drift import vertex_oracle


def evaluate(rows,u,D):
    t=time.perf_counter()
    truth=vertex_oracle(rows,u,D)
    oracle_time=time.perf_counter()-t
    t=time.perf_counter()
    old=joint_endpoint_witness([(t,r) for t,tau,r in rows],u)
    old_time=time.perf_counter()-t
    groups=defaultdict(list)
    for t,tau,r in rows:groups[tau].append((t,r))
    separate=all(joint_endpoint_witness(g,u) is not None for g in groups.values())
    t=time.perf_counter()
    new=joint_drift_witness(rows,u,D)
    new_time=time.perf_counter()-t
    assert (truth is not None)==(new is not None)
    return dict(rows=[[str(v) for v in row] for row in rows],u=str(u),D=str(D),
                oracle=truth is not None,stationary=old is not None,epoch_separate=separate,
                shared_drift=new is not None,witness=None if new is None else list(map(str,new)),
                old_seconds=old_time,new_seconds=new_time,oracle_seconds=oracle_time)


def panel():
    rng=Random(20270102)
    u,D=F(1,20),F(1,5)
    for i in range(160):
        # Independent bounded noise at each observed point, with known latent
        # shared endpoint and drift parameters. Includes zero drift and both signs.
        a,b,d=F(rng.randrange(-5,6),100),F(rng.randrange(-5,6),100),F(rng.randrange(-20,21),100)
        rows=[]
        for tau in (F(-1),F(0),F(1)):
            t=F(rng.randrange(1,10),10);e=F(rng.randrange(-5,6),100)
            rows.append((t,tau,(1-t)*a+t*b+tau*d+e))
        result=evaluate(rows,u,D)
        assert result["oracle"]
        yield dict(family="valid_linear_drift",**result)
    for i in range(160):
        # Curved time offset at one optical coordinate; individual epochs can
        # fit separate endpoint calibrations while a common affine drift cannot.
        t=F(rng.randrange(1,10),10);sign=rng.choice((-1,1))
        rows=[(t,tau,sign*(F(rng.randrange(75,96),1000) if tau else -F(rng.randrange(75,96),1000)))
              for tau in (F(-1),F(0),F(1))]
        result=evaluate(rows,u,D)
        assert not result["oracle"]
        yield dict(family="invalid_curved_drift",**result)
    for i in range(160):
        u,D=F(rng.randrange(5),20),F(rng.randrange(6),20)
        rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),
               F(rng.randrange(-30,31),100)) for _ in range(rng.randrange(2,6))]
        yield dict(family="unselected_random_oracle",**evaluate(rows,u,D))


if __name__=="__main__":
    p=ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    with a.out.open("w") as f:
        for row in panel():f.write(json.dumps(row)+"\n")
