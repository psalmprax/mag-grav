"""Counterbalanced 2x2 trial separating layout and prefix sharing effects."""
from itertools import permutations
from math import ceil, comb
from random import Random
from statistics import median
from .blind_pairs import digest

ARMS = ("control", "layout", "prefix", "both")
CONTRASTS = (("control", "layout"), ("control", "prefix"), ("control", "both"),
             ("prefix", "both"), ("layout", "both"))


def design(fixtures, methods, seed):
    if (len(fixtures) != 24 or len(set(fixtures)) != 24 or set(methods) != set(ARMS)
            or len(set(methods.values())) != 4 or type(seed) is not int or
            any(type(v) is not str or not v for v in [*fixtures, *methods.values()])):
        raise ValueError("24 unique fixtures and four distinct methods required")
    inputs = sorted(fixtures)
    orders = list(map(list, permutations(ARMS)))
    rng = Random(seed)
    rng.shuffle(inputs)
    rng.shuffle(orders)
    return dict(seed=seed, inputs=inputs, orders=orders, methods=dict(methods))


def evaluate(plan, lock, rows):
    if (len(rows) != 24 or digest(plan) != lock or
            design(plan["inputs"], plan["methods"], plan["seed"]) != plan):
        raise ValueError("invalid precommitment")
    for idx, order, row in zip(plan["inputs"], plan["orders"], rows):
        if (row["input"] != idx or row["order"] != order or set(row["ns"]) != set(ARMS)
                or set(row["output"]) != set(ARMS) or len(set(row["output"].values())) != 1
                or any(type(v) is not str or len(v) != 64 or any(c not in "0123456789abcdef" for c in v)
                       for v in row["output"].values())
                or any(type(t) is not int or not 1 <= t <= 10**15 for t in row["ns"].values())):
            raise ValueError("invalid timing or output mismatch")
    stats = {}
    for control, candidate in CONTRASTS:
        a, b = ([r["ns"][k] for r in rows] for k in (control, candidate))
        p95 = [sorted(v)[ceil(.95*len(rows))-1] for v in (a, b)]
        speedup = median(x/y for x, y in zip(a, b))
        wins = sum(x > y for x, y in zip(a, b))
        tail = sum(comb(24, k) for k in range(wins, 25))/2**24
        stats[control+"_"+candidate] = dict(speedup=speedup, wins=wins, p95=p95,
            passed=tail*len(CONTRASTS) <= .05 and speedup >= 1.03 and p95[1] <= p95[0])
    # Never credit a joint candidate for a gain explained by one factor.
    if all(stats[k+"_both"]["passed"] for k in ("control", "prefix", "layout")):
        pick = "both"
    elif stats["control_prefix"]["passed"]:
        pick = "prefix"
    elif stats["control_layout"]["passed"]:
        pick = "layout"
    else:
        pick = "control"
    return dict(stats=stats, eligible=pick, evidence=digest(rows))
