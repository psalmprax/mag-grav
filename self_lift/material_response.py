"""Two-level material-response rejection screen, not a material or lift design."""
from dataclasses import dataclass
import math
from fractions import Fraction


@dataclass(frozen=True)
class Response:
    energy: float
    charge: float
    gap: float
    susceptibility: float


@dataclass(frozen=True)
class TwoLevel:
    """H(phi)=H0+phi Q; real symmetric 2x2 matrices in consistent units.

    Entries are (00, 01, 11). Q is hypothetical scalar charge, not electric
    charge. No physical coupling constants are inferred from this model.
    """
    H0: tuple
    Q: tuple

    def __post_init__(self):
        for row in (self.H0, self.Q):
            if not isinstance(row, tuple) or len(row) != 3 or not all(
                    math.isfinite(x) for x in row):
                raise ValueError('three finite symmetric matrix entries required')

    @staticmethod
    def parts(row):
        a, b, d = row
        return a/2+d/2, b, a/2-d/2

    def charge_range(self):
        t, x, z = self.parts(self.Q)
        w = math.hypot(x, z)
        return t-w, t+w

    def ground(self, phi):
        if not math.isfinite(phi):
            raise ValueError('finite field required')
        t, x, z = self.parts(self.H0)
        a, b, d = self.parts(self.Q)
        x, z = x+phi*b, z+phi*d
        r = math.hypot(x,z)
        if not math.isfinite(r) or r <= 0:
            raise ValueError('degenerate or nonfinite spectral gap')
        ux, uz = x/r, z/r
        # Hellmann-Feynman derivative and negative curvature of ground energy.
        values = (t+phi*a-r, a-ux*b-uz*d, 2*r,
                  -(ux*d-uz*b)**2/r)
        if not all(math.isfinite(v) for v in values):
            raise ValueError('nonfinite response')
        return Response(*values)

    def charge_interval(self, phi, energy_budget):
        """Necessary outer bound for any density matrix with excitation <= E.

        Trace distance from the nondegenerate ground state is <= sqrt(E/gap).
        This is not a sufficient preparation protocol or a switching-work bound.
        """
        if not math.isfinite(energy_budget) or energy_budget < 0:
            raise ValueError('nonnegative finite excitation budget required')
        g = self.ground(phi)
        lo, hi = self.charge_range()
        delta = (hi-lo)*math.sqrt(min(1.,energy_budget/g.gap))
        return max(lo,g.charge-delta), min(hi,g.charge+delta)

    def reversal_screen(self, phi, energy_budget):
        """Negative charge is necessary for repulsion by a positive source."""
        lo, hi = self.charge_interval(phi, energy_budget)
        if lo >= 0:
            return 'negative_charge_excluded_under_model'
        if hi < 0:
            return 'negative_charge_required_under_model'
        return 'negative_charge_not_excluded_not_demonstrated'


def closed_energy_ledger(reservoir_before, material_before, transfer):
    """Exact redistribution in a fixed closed rest-frame energy budget (joules).

    No work on the environment, radiation loss, or change in binding energy.
    This is accounting only, not a gravitational source model.
    """
    def exact(x):
        if type(x) not in (int,str,Fraction):
            raise ValueError('exact energy required')
        return Fraction(x)
    r,m,d = map(exact,(reservoir_before,material_before,transfer))
    if min(r,m,r-d,m+d)<0:
        raise ValueError('negative subsystem energy')
    c2 = 299792458**2
    return {'reservoir_after':r-d,'material_after':m+d,
            'material_mass_delta':d/c2,'total_mass_delta':Fraction(0)}
