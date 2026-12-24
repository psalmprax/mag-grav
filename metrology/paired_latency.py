"""Counterbalanced three-way comparison with independent record replay.

The commitment is a local consistency check. A trusted observer must retain
it independently if protection against deliberate rewriting is required.
"""
import itertools
from math import ceil, comb
import random
from statistics import median
from .blind_pairs import digest

ARMS = ("base", "fixed", "trial")


def design(inputs, methods, seed):
    if (type(seed) is not int or len(methods) != 3 or len(inputs) % 6 or
            not 18 <= len(inputs) <= 240 or
            any(type(x) is not str or not x or len(x) > 1024 for x in (*inputs, *methods))
            or len(set(inputs)) != len(inputs) or len(set(methods)) != 3):
        raise ValueError("distinct methods and inputs required in complete blocks")
    rng = random.Random(seed)
    fixtures = sorted(inputs)
    rng.shuffle(fixtures)
    orders = []
    for _ in range(len(inputs)//6):
        block = list(itertools.permutations(ARMS))
        rng.shuffle(block)
        orders.extend(map(list, block))
    return dict(seed=seed, methods=list(methods), inputs=fixtures, orders=orders)


def contrast(rows, control, candidate):
    a = [r["ns"][control] for r in rows]
    b = [r["ns"][candidate] for r in rows]
    n = len(rows)
    wins = sum(x > y for x, y in zip(a, b))
    # Count ties as losses. Three planned contrasts in one experiment.
    tail = sum(comb(n, k) for k in range(wins, n+1)) / 2**n
    speed = median(x/y for x, y in zip(a, b))
    p95 = [sorted(v)[ceil(.95*n)-1] for v in (a, b)]
    return dict(speedup=speed, wins=wins, p95_ns=p95, sign_tail=tail,
                passed=speed >= 1.03 and p95[1] <= p95[0] and 3*tail <= .05)


def decide(plan, commitment, rows):
    """Reject partial, reordered or mismatched records before scoring."""
    if (digest(plan) != commitment or
            design(plan["inputs"], plan["methods"], plan["seed"]) != plan or
            len(rows) != len(plan["inputs"])):
        raise ValueError("changed plan or incomplete rows")
    for row, key, order in zip(rows, plan["inputs"], plan["orders"]):
        if (row["input"] != key or row["order"] != order or set(row["ns"]) != set(ARMS)
                or any(type(v) is not int or not 1 <= v <= 10**15 for v in row["ns"].values())
                or set(row["output"]) != set(ARMS) or
                any(type(v) is not str or len(v) != 64 or
                    any(c not in '0123456789abcdef' for c in v) for v in row["output"].values()) or
                len(set(row["output"].values())) != 1):
            raise ValueError("invalid trial, mismatched outputs or timing")
    fixed = contrast(rows, "base", "fixed")
    trial = contrast(rows, "base", "trial")
    extra = contrast(rows, "fixed", "trial")
    winner = ("trial" if trial["passed"] and extra["passed"] else
              "fixed" if fixed["passed"] else "base")
    return dict(winner=winner, fixed=fixed, trial=trial, against_fixed=extra,
                record_digest=digest(rows))
