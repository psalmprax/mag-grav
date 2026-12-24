"""Check an integer trajectory of an autonomous polynomial map by induction."""
from fractions import Fraction


def certify(initial, transition, coordinates):
    """Terms are [integer coefficient, exponent vector], one term list per output."""
    size = len(initial)
    if not 1 <= size <= 16 or len(transition)!=size or len(coordinates)!=size:
        raise ValueError("incompatible dimensions")
    if any(type(x) is not int for x in initial):
        raise ValueError("integer initial state required")
    for start,coefficients in zip(initial,coordinates):
        if (not 1 <= len(coefficients) <= 17 or any(type(x) is not int for x in coefficients)
                or coefficients[0]!=start):
            raise ValueError("incorrect initial value or polynomial")
    degrees = [len(c)-1 for c in coordinates]
    bounds = []
    for i,terms in enumerate(transition):
        bound = degrees[i]
        if len(terms)>64:
            raise ValueError("transition too large")
        for coefficient,powers in terms:
            if (type(coefficient) is not int or len(powers)!=size or
                any(type(e) is not int or e<0 for e in powers) or sum(powers)>4):
                raise ValueError("invalid polynomial transition")
            bound = max(bound,sum(d*e for d,e in zip(degrees,powers)))
        bounds.append(bound)
    def value(c,n):
        basis = Fraction(1)
        result = Fraction(c[0])
        for j,coefficient in enumerate(c[1:],1):
            basis = basis*(n+1-j)/j
            result += basis*coefficient
        return result
    for n in range(max(bounds)+1):
        state = [value(c,n) for c in coordinates]
        for i,terms in enumerate(transition):
            if n>bounds[i]:
                continue
            total = 0
            for coefficient,powers in terms:
                term = coefficient
                for x,e in zip(state,powers):
                    term *= x**e
                total += term
            if total != value(coordinates[i],n+1):
                raise ValueError(f"polynomial transition fails at step {n}, coordinate {i}")
    # Each difference P_i(n+1)-F_i(P(n)) vanishes at more distinct
    # integers than its degree. Initial equality now gives induction.
    return dict(domain="integers",scope="all nonnegative indices from this initial state",
                degree_bounds=bounds,points_per_coordinate=[b+1 for b in bounds])
