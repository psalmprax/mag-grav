"""Exact radial inverse-equilibrium screen; not a physical lift mechanism."""
from fractions import Fraction as F


def q(value):
    if type(value) not in (int, str, F):
        raise ValueError("use exact integers, rational strings or Fraction")
    return F(value)


class Model:
    """U=-1/x + C*s/x**n + k*(s-b)**2/2; x=r/R, energy GMm/R.

    Positive internal and radial inertia assumed. Earth is an external
    interaction partner; C*s/x**n is hypothetical, not an observed force.
    """
    def __init__(self, n, coupling, stiffness, bias):
        if type(n) is not int or not 1 <= n <= 16:
            raise ValueError("n must be an integer in [1,16]")
        self.n, self.C, self.k, self.b = n, q(coupling), q(stiffness), q(bias)
        if self.C < 0 or self.k <= 0:
            raise ValueError("nonnegative coupling and positive stiffness required")

    def evaluate(self, x, s):
        x, s = q(x), q(s)
        if x <= 0:
            raise ValueError("positive radius required")
        n, C, k, b = self.n, self.C, self.k, self.b
        u = -1/x + C*s/x**n + k*(s-b)**2/2
        gradient = (1/x**2 - n*C*s/x**(n+1), C/x**n + k*(s-b))
        hxx = -2/x**3 + n*(n+1)*C*s/x**(n+2)
        hxs = -n*C/x**(n+1)
        return u, gradient, (hxx, hxs, k)

    def relaxed_state(self, x):
        x = q(x)
        if x <= 0:
            raise ValueError("positive radius required")
        return self.b - self.C/(self.k*x**self.n)

    def screen(self, x, s):
        _, grad, (a, b, d) = self.evaluate(x, s)
        effective = a-b*b/d
        if grad != (0, 0):
            decision = "not_equilibrium"
        elif effective > 0:
            decision = "strict_radial_minimum"
        elif effective < 0:
            decision = "unstable_radial_equilibrium"
        else:
            decision = "degenerate_needs_higher_order"
        return {"decision": decision, "radial_force": -grad[0],
                "internal_force": -grad[1], "clamped_stiffness": a,
                "relaxed_stiffness": effective}


def inverse(n, radius, state, stiffness):
    """Solve both stationarity equations for hypothetical coupling and bias."""
    x, s, k = q(radius), q(state), q(stiffness)
    if type(n) is not int or not 1 <= n <= 16 or x < 1 or s <= 0 or k <= 0:
        raise ValueError("outside-Earth radius and positive state/stiffness required")
    C = x**(n-1)/(n*s)
    b = s+C/(k*x**n)
    return Model(n, C, k, b)


def passive_force(radius, gravity_ratio):
    """Outward force with constant passive charge ratio and positive inertia."""
    x = q(radius)
    if x < 1:
        raise ValueError("outside-Earth radius required")
    return -q(gravity_ratio)/x**2
