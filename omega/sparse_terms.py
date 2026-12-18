"""Finite polynomial discovery with dimensionless coefficients and exact data."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import prod


def rational(x):
    if type(x) not in (int, Q):
        raise ValueError("use exact rationals")
    return Q(x)


def unique(matrix):
    """Solve an overdetermined augmented system. Reject rank deficiency."""
    width = len(matrix[0])-1
    for j in range(width):
        k = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if k is None:
            return None
        matrix[j], matrix[k] = matrix[k], matrix[j]
        p = matrix[j][j]
        matrix[j] = [v/p for v in matrix[j]]
        for i, row in enumerate(matrix):
            if i != j:
                matrix[i] = [v-row[j]*u for v, u in zip(row, matrix[j])]
    if any(row[-1] for row in matrix[width:]):
        return None
    return tuple(row[-1] for row in matrix[:width])


def discover(units, target, train, holdout, tolerance=0):
    """Generate degree 0..3 monomials, fit up to two terms on train only.

    units and target are (kg, m, s) integer exponents. Return every identified
    exact fit and its worst held-out error. A failed holdout never triggers refit.
    """
    if not 1 <= len(units) <= 5 or not train or not holdout:
        raise ValueError("need 1..5 inputs and two nonempty splits")
    for dim in [target, *units]:
        if len(dim) != 3 or any(type(d) is not int for d in dim):
            raise ValueError("invalid units")
    tolerance = rational(tolerance)
    def clean(rows):
        if any(len(row) != len(units)+1 for row in rows):
            raise ValueError("wrong record width")
        return [tuple(map(rational, row)) for row in rows]
    train, holdout = clean(train), clean(holdout)
    if tolerance < 0 or {r[:-1] for r in train} & {r[:-1] for r in holdout}:
        raise ValueError("invalid tolerance or split leakage")
    terms = [t for d in range(4) for t in combinations_with_replacement(range(len(units)), d)
             if tuple(sum(units[i][j] for i in t) for j in range(3)) == tuple(target)]

    def feature(row, t):
        return prod((row[i] for i in t), start=Q(1))

    fits = []
    for size in range(3):
        for basis in combinations(terms, size):
            coeff = unique([[feature(r, t) for t in basis]+[r[-1]] for r in train])
            if coeff is None or 0 in coeff:
                continue
            err = max(abs(sum(c*feature(r, t) for c, t in zip(coeff, basis))-r[-1])
                      for r in holdout)
            fits.append(dict(terms=basis, coefficients=coeff, worst_error=err,
                             passes=err <= tolerance))
    return fits
