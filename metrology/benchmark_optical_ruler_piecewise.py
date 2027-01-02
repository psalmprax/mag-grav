"""Fresh preregistered synthetic optical calibration comparison; no physical data."""
import json,time
from pathlib import Path
from argparse import ArgumentParser
from fractions import Fraction as F
from random import Random
from .optical_ruler_holdout import joint_endpoint_witness
from .optical_ruler_drift import joint_drift_witness
from .optical_ruler_piecewise import piecewise_witness
from .test_optical_ruler_piecewise import vertex_oracle4


def timed(call,*args):
    t=time.perf_counter();value=call(*args);return value,time.perf_counter()-t


def evaluate(rows,u,D,J):
    truth,ot=timed(vertex_oracle4,rows,u,D,J)
    old,st=timed(joint_endpoint_witness,[(t,r) for t,_,r in rows],u)
    shared,dt=timed(joint_drift_witness,rows,u,D)
    new,nt=timed(piecewise_witness,rows,u,D,J)
    free,ft=timed(piecewise_witness,rows,u,D,2*D)
    assert (truth is not None)==(new is not None),(rows,u,D,J,truth,new)
    return dict(rows=[[str(v)for v in row]for row in rows],u=str(u),D=str(D),J=str(J),
                oracle=truth is not None,stationary=old is not None,shared=shared is not None,
                piecewise=new is not None,unbounded_change=free is not None,
                witness=None if new is None else list(map(str,new)),
                oracle_witness=None if truth is None else list(map(str,truth)),
                stationary_seconds=st,shared_seconds=dt,new_seconds=nt,
                unbounded_change_seconds=ft,oracle_seconds=ot)


def panel():
    rng=Random(20270119)
    u,D,J=F(1,25),F(1,4),F(7,20)
    for _ in range(120):
        a,b=F(rng.randrange(-4,5),100),F(rng.randrange(-4,5),100)
        d=F(rng.randrange(-25,26),100);rows=[]
        for tau in (-1,0,1):
            t=F(rng.randrange(1,10),10);e=F(rng.randrange(-4,5),100)
            rows.append((t,F(tau),(1-t)*a+t*b+tau*d+e))
        result=evaluate(rows,u,D,J)
        assert result["oracle"] and result["shared"]
        yield dict(family="valid_linear",**result)
    u,D,J=F(1,40),F(1,4),F(7,20)
    for _ in range(120):
        t=F(rng.randrange(1,10),10);a,b=F(rng.randrange(-2,3),100),F(rng.randrange(-2,3),100)
        sign=rng.choice((-1,1));d0=-sign*F(rng.randrange(13,18),100);d1=sign*F(rng.randrange(12,17),100)
        rows=[(t,F(tau),(1-t)*a+t*b+tau*(d1 if tau>0 else d0)+F(rng.randrange(-2,3),100))
              for tau in(-1,0,1)]
        result=evaluate(rows,u,D,J)
        assert result["oracle"] and not result["shared"]
        yield dict(family="valid_nonstationary",**result)
    u,D,J=F(1,100),F(3,10),F(1,10)
    for _ in range(120):
        t=F(rng.randrange(1,10),10);a,b=F(rng.randrange(-1,2),100),F(rng.randrange(-1,2),100)
        sign=rng.choice((-1,1));d0=-sign*F(rng.randrange(23,28),100);d1=sign*F(rng.randrange(23,28),100)
        rows=[(t,F(tau),(1-t)*a+t*b+tau*(d1 if tau>0 else d0)+F(rng.randrange(-1,2),100))
              for tau in(-1,0,1)]
        result=evaluate(rows,u,D,J)
        assert not result["oracle"] and result["unbounded_change"]
        yield dict(family="invalid_excess_change",**result)
    for _ in range(120):
        u,D=F(rng.randrange(5),20),F(rng.randrange(6),20)
        J=D*F(rng.randrange(5),2)
        rows=[(F(rng.randrange(1,10),10),F(rng.randrange(-4,5),4),F(rng.randrange(-30,31),100))
              for _ in range(rng.randrange(2,5))]
        yield dict(family="unselected_random_oracle",**evaluate(rows,u,D,J))


if __name__=="__main__":
    p=ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    with a.out.open("w")as f:
        for i,row in enumerate(panel(),1):
            f.write(json.dumps(row)+"\n")
            if i%120==0:
                f.flush();print("controls",i,flush=True)
