"""Recompute the GPU benchmark's schedule, mathematical outputs and comparison.

This verifies record consistency. It cannot authenticate a device or a clock.
"""
from hashlib import sha256
from itertools import product
from statistics import median
import numpy as np
from .paired_latency import design, digest, decide

SHAPES = ((47,256,768), (32,512,256), (65,257,513))


def reference_hash(shape, seed):
    m,k,n = shape
    rng = np.random.default_rng(seed)
    q = rng.integers(-127,128,(k,n),dtype=np.int8)
    exponents = rng.integers(-9,-1,n)
    x = rng.integers(-16,17,(m,k))
    # Integer accumulation followed by one exact power of two scaling.
    if 16*127*k >= 2**24:
        raise ValueError("fixture exceeds exact range")
    y = np.ldexp((x.astype(np.int32)@q.astype(np.int32)).astype(np.float32),exponents-3)
    return sha256(y.astype("<f4",copy=False)).hexdigest()


def verify_case(case, shape, replica):
    if (tuple(case["shape"])!=shape or case["expanded_bytes"]!=4*shape[1]*shape[2]
            or type(case["tuning_ns"]) is not int or case["tuning_ns"]<=0):
        raise ValueError("shape mismatch")
    configs = {"raw":list(product((1,2,4,6),(64,128,256))),
               "triton":list(product((16,32,64),(32,64),(16,32)))}
    times = case["calibration"]
    if set(times)!={str((k,s)) for k,options in configs.items() for s in options} or any(
            len(seq)!=8 or any(type(t) is not int or not 1<=t<=10**15 for t in seq)
            for seq in times.values()):
        raise ValueError("unmatched calibration budgets")
    picks = {f:min(opts,key=lambda x:median(times[str((f,x))])) for f,opts in configs.items()}
    methods = [("torch_mm",()),("triton",picks["triton"]),("raw",picks["raw"])]
    ids = [str(i+1000*replica) for i in range(100,124)]
    plan = design(ids,list(map(str,methods)),814+replica)
    if plan!=case["plan"]:
        raise ValueError("selection mismatch")
    result = decide(plan,case["commitment"],case["rows"])
    if result!=case["result"]:
        raise ValueError("wrong decision")
    for r in case["rows"]:
        if r["output"]["base"]!=reference_hash(shape,int(r["input"])):
            raise ValueError("incorrect projection")
    return result


def certify(reports):
    if len(reports)!=2 or any(r["status"]!="measured" for r in reports):
        raise ValueError("two physical measurement runs required")
    if [r["replica"] for r in reports]!=[0,1]:
        raise ValueError("missing independent replica")
    fields = ("gpu","torch","triton","cupy","driver","runtime","capability","source")
    if any(not reports[0].get(k) or reports[0][k]!=reports[1].get(k) for k in fields):
        raise ValueError("incompatible measurement environment")
    versions = [r.get("protocol",1) for r in reports]
    if versions not in ([1,1],[2,2]):
        raise ValueError("incompatible measurement protocols")
    if versions==[2,2]:
        if (any(not reports[0].get(k) or reports[0][k]!=reports[1].get(k)
                for k in ("host","pci_bus")) or
            any(type(r.get("pid")) is not int or r["pid"]<1 for r in reports) or
            reports[0]["pid"]==reports[1]["pid"]):
            raise ValueError("require independent processes on the same host and PCI device")
    decisions = []
    for r in reports:
        if len(r["cases"])!=len(SHAPES):
            raise ValueError("missing case")
        decisions.append([verify_case(case,shape,r["replica"]) for case,shape in zip(r["cases"],SHAPES)])
    # The strategy can choose a different implementation per shape, but
    # the nominated GTC configuration must repeat across the two studies.
    repeated = all(a["plan"]["methods"][2]==b["plan"]["methods"][2]
                   for a,b in zip(reports[0]["cases"], reports[1]["cases"]))
    return dict(passed=repeated and all(s["winner"]=="trial" for row in decisions for s in row),
                same_choices=repeated, reports=list(map(digest,reports)), decisions=decisions)
