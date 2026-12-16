"""Exact finite-dimensional charge exclusion; synthetic models only."""
from dataclasses import dataclass
from fractions import Fraction as F


def rational(x):
    if type(x) not in (int, str, F):
        raise ValueError('exact rational input required')
    return F(x)


def matrix(a):
    n = len(a)
    if not 1 <= n <= 32 or any(len(row) != n for row in a):
        raise ValueError('square matrix of dimension 1..32 required')
    a = tuple(tuple(rational(x) for x in row) for row in a)
    if any(a[i][j] != a[j][i] for i in range(n) for j in range(i)):
        raise ValueError('real symmetric matrix required')
    return a


def psd(a):
    """Exact Schur complements, including singular zero pivots."""
    a = [list(row) for row in matrix(a)]
    while a:
        pivot = a[0][0]
        if pivot < 0 or (pivot == 0 and any(a[0][1:])):
            return False
        a = [[a[i][j] - (a[i][0]*a[0][j]/pivot if pivot else 0)
              for j in range(1, len(a))] for i in range(1, len(a))]
    return True


def shifted(a, s):
    return tuple(tuple(x - (s if i == j else 0) for j, x in enumerate(row))
                 for i, row in enumerate(a))


def spectral_bracket(a, bits=24):
    a = matrix(a)
    if type(bits) is not int or not 1 <= bits <= 64:
        raise ValueError('1..64 bisection steps required')
    lo = min(row[i] - sum(abs(x) for j, x in enumerate(row) if i != j)
             for i, row in enumerate(a))
    hi = min(row[i] for i, row in enumerate(a))
    for _ in range(bits):
        mid = (lo + hi)/2
        if psd(shifted(a, mid)):
            lo = mid
        else:
            hi = mid
    return lo, hi


@dataclass(frozen=True)
class Certificate:
    multiplier: F
    spectral_lower: F
    ground_upper: F
    budget: F
    lower: F
    ground_trial: tuple[F, ...] | None = None


def _trial_energy(h, trial):
    if not isinstance(trial, (tuple, list)) or len(trial) != len(h):
        raise ValueError('trial vector must match the Hamiltonian dimension')
    try:
        v = tuple(rational(x) for x in trial)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError('trial vector must contain exact rationals') from exc
    norm_squared = sum(x*x for x in v)
    if not norm_squared:
        raise ValueError('trial vector must be nonzero')
    return v, sum(v[i]*x*v[j] for i, row in enumerate(h)
                  for j, x in enumerate(row)) / norm_squared


def combined(h, q, lam):
    return tuple(tuple(y + lam*x for x, y in zip(hr, qr))
                 for hr, qr in zip(h, q))


def verify(h, q, budget, cert):
    """Independently verify the dual bound without repeating its search."""
    h, q, budget = matrix(h), matrix(q), rational(budget)
    if len(h) != len(q) or budget < 0 or not isinstance(cert, Certificate):
        return False
    try:
        lam, s, u, e, lower = map(rational, (cert.multiplier,
            cert.spectral_lower, cert.ground_upper, cert.budget, cert.lower))
        diagonal_upper = min(row[i] for i, row in enumerate(h))
        if cert.ground_trial is None:
            ground_upper = diagonal_upper
        else:
            _, ground_upper = _trial_energy(h, cert.ground_trial)
            if ground_upper >= diagonal_upper:
                return False
    except (ValueError, TypeError, ZeroDivisionError):
        return False
    return (lam >= 0 and e == budget and u == ground_upper
            and lower == s - lam*(u + e) and psd(shifted(combined(h, q, lam), s)))


def lower_certificate(h, q, budget, multipliers=(0, F(1,4), F(1,2), 1, 2, 4), bits=24,
                      *, ground_trial=None):
    """For every density matrix with Tr(rho H) <= E0+budget, Tr(rho Q)>=lower.

    Search only improves tightness; every returned certificate is exact.
    A nonzero rational trial vector can tighten the ground-energy upper bound.
    H and Q are fixed-field real symmetric matrices, not measured couplings.
    """
    h, q, budget = matrix(h), matrix(q), rational(budget)
    if len(h) != len(q) or budget < 0 or not 1 <= len(multipliers) <= 32:
        raise ValueError('invalid dimensions, budget or multiplier count')
    u = min(row[i] for i, row in enumerate(h))
    witness = None
    if ground_trial is not None:
        trial, energy = _trial_energy(h, ground_trial)
        if energy < u:
            u, witness = energy, trial
    best = None
    for lam in map(rational, multipliers):
        if lam < 0:
            raise ValueError('nonnegative dual multiplier required')
        s, _ = spectral_bracket(combined(h, q, lam), bits)
        c = Certificate(lam, s, u, budget, s-lam*(u+budget), witness)
        if best is None or c.lower > best.lower:
            best = c
    if not verify(h, q, budget, best):
        raise ArithmeticError('certificate failed verification')
    return best


def charge_bounds(h, q, budget, **kwargs):
    q = matrix(q)
    neg = tuple(tuple(-x for x in row) for row in q)
    return lower_certificate(h, q, budget, **kwargs), lower_certificate(h, neg, budget, **kwargs)


def synthetic_pair():
    """Four-dimensional two-spin exchange model, normalized arbitrary units."""
    h = ((0,0,0,0),(0,1,F(1,2),0),(0,F(1,2),1,0),(0,0,0,2))
    q = ((2,0,0,F(1,2)),(0,0,0,0),(0,0,0,0),(F(1,2),0,0,-2))
    return h, q
