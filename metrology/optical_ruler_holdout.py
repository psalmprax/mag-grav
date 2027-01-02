"""Exact synthetic optical-ruler affine-calibration falsification.

Not a physical device model or a claim of accuracy. A passing result means only
that sealed withheld readings agree with a declared bounded affine model.
"""
from fractions import Fraction
from hashlib import sha256
import json
import re

ID = re.compile(r"[A-Za-z0-9_-]{1,48}")

def seal(record):
    return sha256(json.dumps(record, sort_keys=True, separators=(",", ":"),
                             allow_nan=False).encode()).hexdigest()

def exact(value):
    if type(value) not in (str, int):
        raise ValueError("use exact rational strings or integers")
    return Fraction(value)

def joint_endpoint_witness(constraints, uncertainty):
    """Clip the exact endpoint-error box by all affine observation strips.

    Each constraint is (interpolation coefficient, central residual). Both
    calibration endpoints must be shared across every holdout, unlike an
    independent interval test per reading. Return one rational feasible
    endpoint-error witness or None; a degenerate point/segment is allowed.
    """
    u = uncertainty
    polygon = [(-u,-u), (u,-u), (u,u), (-u,u)]
    for t, residual in constraints:
        for a,b,c in ((1-t,t,residual+u), (t-1,-t,u-residual)):
            if not polygon:
                return None
            clipped = []
            for p,q in zip(polygon, polygon[1:]+polygon[:1]):
                d = a*p[0]+b*p[1]-c
                e = a*q[0]+b*q[1]-c
                if d <= 0:
                    clipped.append(p)
                if (d < 0 < e) or (e < 0 < d):
                    alpha = d/(d-e)
                    clipped.append(tuple(x+alpha*(y-x) for x,y in zip(p,q)))
            # Remove exact duplicates; degenerate faces are still admissible.
            polygon = list(dict.fromkeys(clipped))
    if not polygon:
        return None
    witness = polygon[0]
    if any(not -u <= v <= u for v in witness):
        raise ArithmeticError("endpoint witness outside calibration interval")
    if any(abs((1-t)*witness[0]+t*witness[1]-residual)>u
           for t,residual in constraints):
        raise ArithmeticError("endpoint witness violates shared holdout")
    return witness


def evaluate(plan, plan_sha, readings, readings_sha):
    """Plan and blinded raw readings must both match separately sealed digests."""
    if seal(plan) != plan_sha or seal(readings) != readings_sha:
        raise ValueError("unsealed or changed input")
    if (plan.get("schema") != "optical-ruler-holdout-v1"
            or plan.get("data_scope") != "synthetic"):
        raise ValueError("unsupported schema")
    train, holdout = plan["training"], plan["holdout"]
    if len(train) != 2 or not 2 <= len(holdout) <= 64:
        raise ValueError("two calibration endpoints and 2–64 holdouts required")
    rows = train + holdout
    ids = [row["id"] for row in rows]
    if any(type(x) is not str or not ID.fullmatch(x) for x in ids) or len(set(ids)) != len(ids):
        raise ValueError("invalid or duplicate measurement IDs")
    if set(ids) != set(readings):
        raise ValueError("incomplete or unexpected readings")
    x0, x1 = map(lambda row: exact(row["reference_mm"]), train)
    if not x0 < x1:
        raise ValueError("strictly increasing calibration endpoints required")
    if any(not x0 < exact(r["reference_mm"]) < x1 for r in holdout):
        raise ValueError("holdouts must be strictly inside the calibrated domain")
    u = exact(plan["reading_uncertainty_mm"])
    tolerance = exact(plan["max_residual_uncertainty_mm"])
    if u < 0 or tolerance <= 0:
        raise ValueError("invalid uncertainty budget")
    y0, y1 = [exact(readings[r["id"]]) for r in train]
    if y1-y0 <= 2*u:
        raise ValueError("positive optical scale not established")
    # Convex exact interpolation; no extrapolation or holdout refitting.
    checks = []
    constraints = []
    for r in holdout:
        t = (exact(r["reference_mm"])-x0)/(x1-x0)
        expected = (1-t)*y0+t*y1
        observed = exact(readings[r["id"]])
        constraints.append((t, observed-expected))
        low, high = observed-expected-2*u, observed-expected+2*u
        checks.append({"id": r["id"], "expected_mm": str(expected),
                       "residual_interval_mm": [str(low), str(high)],
                       "consistent": low <= 0 <= high,
                       "informative": -tolerance <= low <= high <= tolerance})
    witness = joint_endpoint_witness(constraints, u)
    decision = ("falsified_affine_model" if witness is None
                else "inconclusive_uncertainty" if any(not c["informative"] for c in checks)
                else "consistent_within_declared_assumptions")
    return {"schema": "optical-ruler-holdout-receipt-v1", "data_scope": "synthetic",
            "plan_sha256": plan_sha, "readings_sha256": readings_sha, "decision": decision,
            "shared_endpoint_feasible": witness is not None,
            "endpoint_error_witness_mm": None if witness is None else list(map(str,witness)),
            "checks": checks}

if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path
    p = ArgumentParser()
    p.add_argument("plan", type=Path)
    p.add_argument("readings", type=Path)
    p.add_argument("--plan-sha256", required=True)
    p.add_argument("--readings-sha256", required=True)
    args = p.parse_args()
    print(json.dumps(evaluate(json.loads(args.plan.read_text()), args.plan_sha256,
                              json.loads(args.readings.read_text()), args.readings_sha256), indent=2))

def minimal_conflict(constraints, uncertainty, *, max_rows=64):
    """Return original row indices of an irreducible contradiction, or None.

    Exact affine strips in two dimensions admit a conflict of at most three
    rows by Helly's theorem. The endpoint box is always implicit.
    """
    from itertools import islice
    if type(max_rows) is not int or not 1 <= max_rows <= 64:
        raise ValueError("row budget")
    rows = list(islice(constraints, max_rows + 1))
    if len(rows) > max_rows:
        raise ValueError("row budget exceeded")

    def rational(x):
        return x if isinstance(x, Fraction) else exact(x)

    u = rational(uncertainty)
    if u < 0:
        raise ValueError("negative uncertainty")
    rows = [(rational(t), rational(r)) for t, r in rows]

    def feasible(ids):
        return joint_endpoint_witness([rows[i] for i in ids], u) is not None

    active = list(range(len(rows)))
    if feasible(active):
        return None
    for i in reversed(range(len(rows))):
        smaller = [j for j in active if j != i]
        if not feasible(smaller):
            active = smaller
    if len(active) > 3 or any(not feasible([j for j in active if j != i]) for i in active):
        raise ArithmeticError("invalid conflict certificate")
    return tuple(active)
