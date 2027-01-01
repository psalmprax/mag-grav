"""Bounded auto-improvement of generic affine-ledger proof replay.

The original ledger, intervals, model roster and decisions are immutable.
Only original-row Farkas multipliers are replaced. An exact independent
verifier checks each candidate before a strict replay-cost improvement.
"""
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from metrology import scalable_ledger as ledger

PAIR_BUDGET = 4096
MAX_ROUNDS = 32
DEPENDENCE_BUDGET = 100000


def wire(w):
    return {str(i): str(v) for i, v in sorted(w.items()) if v}


def fingerprint(w):
    return hashlib.sha256(json.dumps(wire(w), sort_keys=True,
                                     separators=(",", ":")).encode()).hexdigest()


def cost(rows, w):
    """Deterministic replay work, support count, then JSON payload bytes."""
    return (sum(len(rows[i][0]) + 1 for i in w), len(w),
            len(json.dumps(wire(w), sort_keys=True, separators=(",", ":"))))


def independent_check(rows, w):
    """Direct rational sums by coordinate; independent of search and ledger replay."""
    if not w or any(type(i) is not int or i < 0 or i >= len(rows)
                    or not isinstance(v, Q) or v <= 0
                    or max(v.numerator.bit_length(), v.denominator.bit_length()) > 3402
                    or len(str(v)) > 1024
                    for i, v in w.items()):
        return False
    rhs = sum((rows[i][1] * v for i, v in w.items()), Q(0))
    if rhs >= 0:
        return False
    terms = defaultdict(list)
    for i, v in w.items():
        for k, a in rows[i][0].items():
            terms[k].append(v * a)
    return all(sum(v, Q(0)) == 0 for v in terms.values())


def box_proof(bounds, equations, combo):
    """If a signed combination of original equalities contradicts its box."""
    a = defaultdict(Q)
    b = Q(0)
    for i, weight in combo.items():
        _, ar, br = equations[i]
        for j, v in ar.items():
            a[j] += v * weight
        b += br * weight
    a = {k: v for k, v in a.items() if v}
    lo = sum((v * bounds[k][int(v < 0)] for k, v in a.items()), Q(0))
    hi = sum((v * bounds[k][int(v > 0)] for k, v in a.items()), Q(0))
    if lo <= b <= hi:
        return None
    s = 1 if b < lo else -1
    n = len(bounds)
    proof = {2*k + int(s*v > 0): abs(v) for k,v in a.items()}
    for i, v in combo.items():
        if v:
            proof[2*n + 2*i + int(s*v < 0)] = abs(v)
    return proof


def alternatives(bounds, equations, pair_budget):
    """Fixed finite family: single rows and pair cancellations at shared axes."""
    candidates = []
    incidences = defaultdict(list)
    for i, (_, a, _) in enumerate(equations):
        p = box_proof(bounds, equations, {i: Q(1)})
        if p:
            candidates.append(p)
        for k, v in sorted(a.items()):
            incidences[k].append((i,v))
    seen = set()
    attempted = 0
    truncated = False
    for group in incidences.values():
        for x, (i, vi) in enumerate(group):
            for j, vj in group[x+1:]:
                ratio = -vi/vj
                token = (i,j,ratio)
                if token in seen:
                    continue
                if attempted >= pair_budget:
                    return candidates, attempted, True
                seen.add(token)
                attempted += 1
                p = box_proof(bounds, equations, {i:Q(1),j:ratio})
                if p:
                    candidates.append(p)
    return candidates, attempted, truncated


def dependency(rows, w):
    """Find one exact dependence among current augmented rows; bounded effort."""
    pivots = {}
    operations = 0
    for i in sorted(w):
        a,b = rows[i]
        v = dict(a)
        if b:
            v[-1] = b
        d = {i:Q(1)}
        while v:
            k = min(v)
            if k not in pivots:
                c = v[k]
                v = {j:x/c for j,x in v.items()}
                d = {j:x/c for j,x in d.items()}
                if any(max(x.numerator.bit_length(), x.denominator.bit_length()) > ledger.BITMAX for x in (*v.values(),*d.values())):
                    return None, True
                pivots[k] = (v,d)
                break
            pv,pd = pivots[k]
            c = v[k]
            operations += len(pv)+len(pd)
            if operations > DEPENDENCE_BUDGET:
                return None, True
            for z, p in ((v,pv),(d,pd)):
                for j, x in p.items():
                    val = z.get(j,Q(0)) - c*x
                    if val:
                        z[j] = val
                    else:
                        z.pop(j,None)
                    if val.numerator.bit_length() > ledger.BITMAX or val.denominator.bit_length() > ledger.BITMAX:
                        return None, True
        else:
            return d, False
    return None, False


def neighbours(rows, w, fixed):
    for p in fixed:
        yield p
    # Positive scaling retains the proof. Unique coefficients plus unity make
    # the scaling neighbourhood invariant under a common positive multiplier.
    for scale in sorted(set(w.values())):
        yield {i:v/scale for i,v in w.items()}
    d, limited = dependency(rows,w)
    if limited:
        yield None
    if d:
        for sign in (-1,1):
            t = min((w[i]/abs(v) for i,v in d.items() if sign*v < 0), default=None)
            if t is not None:
                p = {i:v+sign*t*d.get(i,Q(0)) for i,v in w.items()}
                yield {i:v for i,v in p.items() if v}


def minimize(bounds, equations, w, *, pair_budget=PAIR_BUDGET, max_rounds=MAX_ROUNDS):
    if type(pair_budget) is not int or not 0 <= pair_budget <= PAIR_BUDGET:
        raise ValueError("pair budget exceeds supported envelope")
    if type(max_rounds) is not int or not 1 <= max_rounds <= MAX_ROUNDS:
        raise ValueError("round budget exceeds supported envelope")
    rows = ledger.inequalities(bounds,equations)
    if not independent_check(rows,w) or not ledger.valid_farkas(rows,w):
        raise ValueError("unverified incumbent")
    start = cost(rows,w)
    fixed, attempted, truncated = alternatives(bounds,equations,pair_budget)
    independent_checks = 1
    rounds = []
    complete = False
    dim_limited = False
    for _ in range(max_rounds):
        old = cost(rows,w)
        best = w
        checked = rejected = 0
        unique = set()
        for candidate in neighbours(rows,w,fixed):
            if candidate is None:
                dim_limited = True
                continue
            checked += 1
            if not independent_check(rows,candidate) or not ledger.valid_farkas(rows,candidate):
                rejected += 1
                continue
            identity = fingerprint(candidate)
            if identity in unique:
                continue
            unique.add(identity)
            independent_checks += 1
            if cost(rows,candidate) < cost(rows,best):
                best = candidate
        accepted = cost(rows,best) < old
        rounds.append({"before":list(old),"after":list(cost(rows,best)),
                       "candidate_count":checked,"invalid_candidates":rejected,
                       "accepted":accepted,"proof_sha256":fingerprint(best)})
        w = best
        if not accepted:
            complete = not truncated and not dim_limited
            break
    return w, {"before":list(start),"after":list(cost(rows,w)),
               "pair_candidates_attempted":attempted,"pair_budget":pair_budget,
               "independently_verified":independent_checks,"rounds":rounds,
               "plateau":complete,"pair_search_truncated":truncated,
               "dependence_budget_hit":dim_limited,"max_rounds":max_rounds,
               "final_sha256":fingerprint(w)}


def improve(record, baseline=None, **kw):
    """Return original-shaped replayable result and auditable convergence trace."""
    if baseline is None:
        baseline = ledger.analyze(record)
    result = deepcopy(baseline)
    receipt = {"baseline_sha256":ledger.digest(baseline),"models":[],
               "plateau_criterion":"no strictly cheaper verified neighbour in single-row, pair-cancellation, normalization, first augmented-dependence family; budget hits not certified plateaus"}
    if not ledger.replay(record,baseline):
        receipt["status"] = "untouched_unresolved"
        return result, receipt
    for (mid,_,bounds,eq), model in zip(ledger.parse(record), result["models"], strict=True):
        if model["status"] != "inconsistent":
            receipt["models"].append({"id":mid,"status":"untouched_consistent"})
            continue
        w = {int(i):Q(v) for i,v in model["certificate"].items() if Q(v)}
        p, audit = minimize(bounds,eq,w,**kw)
        model["certificate"] = wire(p)
        receipt["models"].append({"id":mid,**audit})
    if not ledger.replay(record,result):
        raise AssertionError("independent full-ledger replay failed")
    receipt.update(status="verified", final_sha256=ledger.digest(result))
    return result, receipt


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    result, receipt = improve(json.loads(args.record.read_text()))
    if args.receipt:
        args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
