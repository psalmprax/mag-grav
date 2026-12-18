"""Exact bounded-error readout of an abstract crossed weak-force measurement."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

CELLS = ((0, 8, 10, 12, 17, 22), (1, 6, 11, 13, 15, 23),
         (2, 4, 9, 16, 18, 20), (3, 5, 7, 14, 19, 21))
LABELS = {slot: (-1 if i < 2 else 1, -1 if i % 2 == 0 else 1)
          for i, cell in enumerate(CELLS) for slot in cell}


def exact(v):
    if type(v) not in (int, str) or len(str(v)) > 80:
        raise ValueError("use bounded decimal or rational strings")
    return F(v)


def solve(a, b):
    a = [list(row) + [v] for row, v in zip(a, b, strict=True)]
    n = len(b)
    for k in range(n):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            raise ValueError("force contrast is not identified under the declared design")
        a[k], a[pivot] = a[pivot], a[k]
        factor = a[k][k]
        a[k] = [v / factor for v in a[k]]
        for i in range(n):
            if i != k:
                factor = a[i][k]
                a[i] = [u - factor * v for u, v in zip(a[i], a[k], strict=True)]
    return [row[-1] for row in a]


def analyze(document):
    rows = document.get("readings")
    if type(rows) is not list or len(rows) != 24:
        return {"result": "not_identified", "reason": "24 synchronized force readings required"}
    if "independent_artifact_bound_uN" not in document:
        return {"result": "not_identified", "reason": "independent specimen-specific artifact bound required"}
    d = exact(document["independent_artifact_bound_uN"])
    if d < 0:
        raise ValueError("negative artifact bound")
    xx, y, e = [], [], []
    last = None
    t0 = exact(rows[0]["t"])
    for i, row in enumerate(rows):
        if (any(type(row.get(k)) is not int for k in ("slot", "sample", "phase"))
                or row["slot"] != i or (row["sample"], row["phase"]) != LABELS[i]):
            raise ValueError("slot or factor labels do not match the declared counterbalance")
        s, p = LABELS[i]
        t = exact(row["t"]) - t0
        if last is not None and t <= last:
            raise ValueError("time stamps must be strictly increasing")
        last = t
        xx.append([F(1), t, t*t, F(s), F(p), F(s*p)])
        y.append(exact(row["force_uN"]))
        e.append(exact(row["error_bound_uN"]))
        if e[-1] < 0:
            raise ValueError("negative per-reading error bound")
    cols = list(zip(*xx, strict=True))
    def dot(l,r): return sum((x*v for x,v in zip(l,r,strict=True)),F(0))
    target = [F(0)]*5 + [F(1)]
    u = solve([[dot(a,b) for b in cols] for a in cols],target)
    w = [dot(row,u) for row in xx]
    moments = [dot(w,c) for c in cols]
    if moments != target:
        raise AssertionError("moment certificate failed")
    included = dot(w,y)
    noise = dot(list(map(abs,w)),e)
    half = noise+d
    l,h = included-half,included+half
    return {"result":"zero_excluded_under_supplied_bounds" if l>0 or h<0 else "zero_not_excluded",
            "interaction_uN":str(included), "interval_uN":[str(l),str(h)],
            "noise_halfwidth_uN":str(noise), "assumed_artifact_bound_uN":str(d),
            "weights":[str(v) for v in w], "exact_moments":[str(v) for v in moments]}


if __name__ == "__main__":
    print(json.dumps(analyze(json.loads(Path(sys.argv[1]).read_text())), indent=2))
