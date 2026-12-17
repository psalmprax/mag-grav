"""R4.7: exact Hermitian charge bounds through realification (synthetic only)."""
from fractions import Fraction as F
from dataclasses import dataclass
from self_lift.certified_response import rational, lower_certificate, verify


def realify(a):
    """Entries are exact real scalars or (real, imaginary) pairs; max 16 states."""
    n = len(a)
    if not 1 <= n <= 16 or any(len(row) != n for row in a):
        raise ValueError('square Hermitian matrix of dimension 1..16 required')
    def pair(x):
        if isinstance(x, (tuple, list)):
            if len(x) != 2:
                raise ValueError('complex entry requires two exact components')
            return tuple(map(rational, x))
        return rational(x), F(0)
    a = tuple(tuple(pair(x) for x in row) for row in a)
    if any(a[i][j] != (a[j][i][0], -a[j][i][1])
           for i in range(n) for j in range(n)):
        raise ValueError('Hermitian matrix required')
    return tuple(tuple(a[i % n][j % n][0] if (i < n) == (j < n)
                       else a[i % n][j % n][1] * (-1 if i < n else 1)
                       for j in range(2*n)) for i in range(2*n))


def trial_vector(h):
    """Floating-point proposal only; exact Rayleigh quotient is checked upstream."""
    import numpy as np
    try:
        scale = max(abs(x) for row in h for x in row)
        if not scale:
            return None
        a = np.array([[float(x/scale) for x in row] for row in h])
        _, v = np.linalg.eigh(a)
        result = tuple(F(float(x)).limit_denominator(4096) for x in v[:, 0])
        return result if any(result) else None
    except (ValueError, OverflowError, np.linalg.LinAlgError):
        return None


@dataclass(frozen=True)
class Bounds:
    lower: object
    negative_upper: object


def _search(h, q, budget, bits, rounds, trial):
    # Geometric expansion followed by local refinement. No optimality claim.
    candidates = (F(0), F(1,4), F(1,2), F(1), F(2), F(4))
    best = lower_certificate(h, q, budget, candidates, bits, ground_trial=trial)
    for _ in range(rounds):
        m = best.multiplier
        step = max(F(1,4), m/2)
        candidates = tuple(sorted({max(F(0), m-step), m, m+step, 2*m+step}))
        new = lower_certificate(h, q, budget, candidates, bits, ground_trial=trial)
        if new.lower <= best.lower:
            break
        best = new
    # Refine around the incumbent with shrinking rational step sizes.
    step = max(F(1,4), best.multiplier/2)
    for _ in range(rounds):
        m = best.multiplier
        new = lower_certificate(h, q, budget, (max(F(0), m-step), m, m+step),
                                bits, ground_trial=trial)
        if new.lower > best.lower:
            best = new
        step /= 2
    return best


def bounds(h, q, budget, *, bits=24, rounds=4):
    if type(rounds) is not int or not 0 <= rounds <= 12:
        raise ValueError('rounds must be an integer in 0..12')
    h, q = realify(h), realify(q)
    if len(h) != len(q):
        raise ValueError('dimension mismatch')
    budget = rational(budget)
    if budget < 0:
        raise ValueError('nonnegative energy budget required')
    trial = trial_vector(h)
    neg = tuple(tuple(-x for x in row) for row in q)
    result = Bounds(_search(h, q, budget, bits, rounds, trial),
                    _search(h, neg, budget, bits, rounds, trial))
    if not verify(h, q, budget, result.lower) or not verify(h, neg, budget, result.negative_upper):
        raise ArithmeticError('certificate replay failed')
    return result


def replay(h, q, budget, result):
    """Verify both bounds against original operators without a floating solve."""
    if not isinstance(result, Bounds):
        return False
    try:
        h, q = realify(h), realify(q)
        neg = tuple(tuple(-x for x in row) for row in q)
        return verify(h, q, budget, result.lower) and verify(h, neg, budget, result.negative_upper)
    except (ValueError, TypeError, ZeroDivisionError):
        return False
