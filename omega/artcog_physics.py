"""Generic normalized exponential-decay uncertainty controls.

Independent research fixture only: no physical parameters, force, apparatus,
or claim of dynamics discovery. Observations are positive scalar values.
"""
from decimal import Decimal, localcontext
from itertools import product
import argparse
import json

D = Decimal

def _d(x):
    value = D(str(x))
    if not value.is_finite():
        raise ValueError("finite input required")
    return value

def _interval(box):
    lo, hi = map(_d, box)
    if lo > hi:
        raise ValueError("inverted interval")
    return lo, hi

def observation_bounds(rate, interval, gain, noise=0):
    """Bounds for gain * exp(-rate * time) + additive bounded noise."""
    r, n = _d(rate), _d(noise)
    t0, t1 = _interval(interval)
    a0, a1 = _interval(gain)
    if min(r, n, t0, a0) < 0:
        raise ValueError("negative input")
    with localcontext() as ctx:
        ctx.prec = 70
        lo = a0 * (-r*t1).exp() - n
        hi = a1 * (-r*t0).exp() + n
        return lo.next_minus(), hi.next_plus()

def ratio_bounds(numerator, denominator):
    a, b = _interval(numerator)
    c, d = _interval(denominator)
    if c <= 0 or a < 0:
        return None
    with localcontext() as ctx:
        ctx.prec = 60
        return (a/d).next_minus(), (b/c).next_plus()

def paired_bounds(rate, first, second, gain, noise=0, *, shared=True):
    """Compare two scalar decay readings. Cancel gain only if shared.

    Time intervals must be strictly ordered. If positivity is not established,
    return unresolved rather than divide. The precision padding is numerical,
    not a general interval-arithmetic certification for arbitrary exponents.
    """
    t0, t1 = _interval(first)
    t2, t3 = _interval(second)
    if t2 <= t1:
        raise ValueError("nonpositive or ambiguous separation")
    old = observation_bounds(rate, (t0,t1), gain, noise)
    new = observation_bounds(rate, (t2,t3), gain, noise)
    independent = ratio_bounds(new, old)
    if independent is None or not shared:
        return independent
    a, _ = _interval(gain)
    # For equal positive gain, additive-error ratio extrema occur at the
    # smallest gain. Numerator/denominator timing extrema remain independent.
    return ratio_bounds(observation_bounds(rate,(t2,t3),(a,a),noise),
                        observation_bounds(rate,(t0,t1),(a,a),noise))

def classify(value, intervals):
    v = _d(value)
    return tuple(i for i, bounds in enumerate(intervals)
                 if bounds is not None and bounds[0] <= v <= bounds[1])

def study():
    """Frozen synthetic, dimensionless fixture; not a tuned physical model."""
    rates = tuple(map(D, ("0.8", "1.0", "1.2")))
    first, second = (D(".98"), D("1.02")), (D("1.98"), D("2.02"))
    noise = D(".001")
    rows = []
    with localcontext() as ctx:
        ctx.prec = 100
        for amplitude_error in map(D, ("0", ".01", ".05", ".1")):
            gain = ((1-amplitude_error)**2, (1+amplitude_error)**2)
            shared = [paired_bounds(r,first,second,gain,noise) for r in rates]
            indep = [paired_bounds(r,first,second,gain,noise,shared=False) for r in rates]
            raw1 = [observation_bounds(r,first,gain,noise) for r in rates]
            raw2 = [observation_bounds(r,second,gain,noise) for r in rates]
            count = dict(readings_per_trial=2, trials=0, raw_pair_unique=0, independent_unique=0,
                         shared_unique=0, incorrect=0, reset_exclusions=0)
            for i, r in enumerate(rates):
                for a, t, u, e, f in product(sorted(set(gain)),first,second,(-noise,noise),(-noise,noise)):
                    y1 = a*(-r*t).exp()+e
                    y2 = a*(-r*u).exp()+f
                    actual = y2/y1
                    ic = classify(actual, indep)
                    sc = classify(actual, shared)
                    raw = set(classify(y1,raw1)) & set(classify(y2,raw2))
                    if i not in raw:
                        raise ArithmeticError("raw pair excluded")
                    count["raw_pair_unique"] += len(raw)==1
                    if i not in ic or i not in sc:
                        raise ArithmeticError("shared observation excluded")
                    count["trials"] += 1
                    count["independent_unique"] += len(ic) == 1
                    count["shared_unique"] += len(sc) == 1
                    count["incorrect"] += (len(sc)==1 and sc!=(i,))
                    for b in sorted(set(gain)):
                        reset_ratio = (b*(-r*u).exp()+f)/y1
                        if i not in classify(reset_ratio, indep):
                            raise ArithmeticError("independent reset excluded")
                        count["reset_exclusions"] += i not in classify(reset_ratio, shared)
            rows.append(dict(amplitude_error=str(amplitude_error), **count))
    return dict(mode="fixture", checks_passed=True, physical_success=False,
                normalized_only=True, study=rows)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--self-test", action="store_true")
    group.add_argument("--study", action="store_true")
    args = parser.parse_args()
    if args.study:
        print(json.dumps({"mode":"study", "verdict":"blocked",
                          "reason":"No authorized calibrated observational input",
                          "physical_success":False}))
        return 2
    print(json.dumps(study(), allow_nan=False))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
