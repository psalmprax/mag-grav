"""Reproducible, scoped comparisons. Run python -m omega.r34."""
import json
from fractions import Fraction as Q
from math import cos, exp, isfinite, pi, sin, sqrt
from pathlib import Path

from omega.r16 import Cell, kernel
from omega.sparse_terms import discover

ROOT = Path(__file__).parent


def read(name):
    return json.loads((ROOT / (name + '_results.json')).read_text())


def normal_form():
    # Dimensionless synthetic amplitude A and control r. Index 0=A, 1=r.
    def rows(values):
        return [(a, r, r*a-a**3) for a in values for r in (-2, 0, 3)]
    return discover([(0, 0, 0)]*2, (0, 0, 0), rows([-2, -1, 1, 2]), rows([-3, 3]))


def oscillator(gain, natural, duration=0.25, steps=1024):
    """Unit mass, x(0)=1, v(0)=0. Compare RK4 with matrix exponential solution."""
    if not all(map(isfinite, (gain, natural, duration))) or min(natural, duration) <= 0:
        raise ValueError("invalid scales")
    if type(steps) != int or steps < 1:
        raise ValueError("invalid step count")
    import cmath
    d = gain**2-natural**2
    z = cmath.sqrt(d)
    s = cmath.sinh(z*duration)/z if z else duration
    reference = exp(gain*duration)*(cmath.cosh(z*duration)-gain*s)
    h = duration/steps

    def rhs(state):
        x, v, work = state
        return v, 2*gain*v-natural**2*x, 2*gain*v*v

    def shift(a, b, factor):
        return tuple(v+h*factor*w for v, w in zip(a, b))

    y = (1., 0., 0.)
    for _ in range(steps):
        a = rhs(y)
        b = rhs(shift(y, a, .5))
        c = rhs(shift(y, b, .5))
        e = rhs(shift(y, c, 1))
        y = shift(y, [(i+2*j+2*k+l)/6 for i, j, k, l in zip(a, b, c, e)], 1)
    x, v, work = y
    residual = (v*v+natural**2*(x*x-1))/2-work
    if not all(map(isfinite, (x, v, work, residual, abs(reference)))):
        raise ArithmeticError("nonfinite solution")
    return dict(oscillatory=d < 0, pump_work=work, energy_residual=residual,
                position_error=abs(x-reference))


def shapes():
    """Two equal point masses with fixed separation, scanned at fixed centroid."""
    source = (Cell(1, ((0, 0),)*3),)
    out = []
    for x, z in [(1, 0), (Q(4,5), Q(3,5)), (Q(3,5), Q(4,5)), (0, 1)]:
        pair = tuple(Cell(1, ((i*x, i*x), (0, 0), (3+i*z, 3+i*z))) for i in (-1, 1))
        f = kernel(source, pair, ('power', 1))[0][2]
        g = kernel(pair, source, ('power', 1))[0][2]
        if f != (-g[1], -g[0]):
            raise ArithmeticError("reciprocity failed")
        out.append(dict(z_offset_m=z, force_N=list(map(float, f))))
    return out


def material():
    """Conditional inverse of R25 under the same bonded-rod assumptions."""
    data = read('r25_material_spectrum')
    ref = data['reference']
    b = ref['base']
    p = data['material'][b['ceramic']]
    a, c = b['magAreaM2'], b['piezoAreaM2']
    rho = a*data['material']['terfenol']['rho']+c*p['rho']
    f = ref['measuredHz']
    effective = ((2*b['lengthM']*f)**2*rho-c*p['E'])/a
    predicted = sqrt((a*b['magModulusPa']+c*p['E'])/rho)/(2*b['lengthM'])
    return dict(reference_Hz=f, predicted_Hz=predicted, relative_error=predicted/f-1,
                inferred_modulus_Pa=effective)


def budget(joules_per_unit, preparation_efficiency, auxiliary_J, recovery):
    """One packet. Charge seed with initial state, credit residual only once."""
    if not all(map(isfinite, (joules_per_unit, preparation_efficiency, auxiliary_J, recovery))):
        raise ValueError("nonfinite budget")
    if not (joules_per_unit > 0 and 0 < preparation_efficiency <= 1
            and auxiliary_J >= 0 and 0 <= recovery <= 1):
        raise ValueError("bad budget")
    r = read('r32_adaptive_network')['coherent']['fine']
    prep = r['initialEnergy']/preparation_efficiency
    left = r['residual']+r['negativeWork']
    gross = (prep+r['positiveWork'])*joules_per_unit+auxiliary_J
    net = gross-recovery*left*joules_per_unit
    useful = r['target']*joules_per_unit
    loss = (prep-r['initialEnergy']+r['dissipation']+(1-recovery)*left)*joules_per_unit+auxiliary_J
    if not all(map(isfinite, (gross, net, useful, loss))) or net <= 0:
        raise ArithmeticError("invalid ledger")
    return dict(gross_J=gross, net_J=net, target_J=useful, losses_J=loss,
                residual_J=net-useful-loss, efficiency=useful/net)


def phase_order(phases):
    """Squared collective order by independent pair correlations."""
    if not phases or not all(map(isfinite, phases)):
        raise ValueError("invalid phases")
    return sum(cos(a-b) for a in phases for b in phases)/len(phases)**2


def phase_counterexample():
    """Test whether simple drive order alone identifies output on the R32 grid."""
    scan = read('r32_adaptive_network')['coherent']['phaseScan']
    pairs = [(a, b) for a in scan for b in scan if a['phase'] < b['phase']
             and abs(phase_order([0, a['phase']])-phase_order([0, b['phase']])) < 1e-12]
    a, b = max(pairs, key=lambda pair: abs(pair[0]['efficiency']-pair[1]['efficiency']))
    return dict(first=a, second=b, squared_drive_order=phase_order([0, a['phase']]))


def winding(samples):
    """Discrete phase winding under a strict sub-pi adjacent phase assumption."""
    if len(samples) < 3 or any(not isfinite(abs(z)) or abs(z) == 0 for z in samples):
        raise ValueError("need a nonzero finite closed contour")
    import cmath
    angles = [cmath.phase(z) for z in samples]
    delta = [(b-a+pi) % (2*pi)-pi for a, b in zip(angles, angles[1:]+angles[:1])]
    if any(abs(x) >= pi-1e-10 for x in delta):
        raise ValueError("ambiguous phase jump")
    return round(sum(delta)/(2*pi))


def phase_fit():
    """Identify the missing quadrature on even slots, test odd slots once."""
    scan = read('r32_adaptive_network')['coherent']['phaseScan']
    if len(scan) != 8 or any(abs(row['phase']-i*pi/4)>1e-10 for i,row in enumerate(scan)):
        raise ValueError("unexpected phase grid")
    y = [r['efficiency'] for r in scan]
    bias = sum(y[::2])/4
    a, b = (y[0]-y[4])/2, (y[2]-y[6])/2
    def error(q):
        return max(abs(bias+a*cos(i*pi/4)+q*sin(i*pi/4)-y[i]) for i in range(1,8,2))
    return dict(cosine=a, sine=b, even_only_error=error(0), signed_error=error(b))


def radiation(power_W, duration_s):
    """Single-pass absorption in vacuum, no re-emission during the interval."""
    if not all(map(isfinite, (power_W, duration_s))) or power_W < 0 or duration_s <= 0:
        raise ValueError("invalid optical inputs")
    c = 299792458
    energy = power_W*duration_s
    if not isfinite(energy):
        raise ArithmeticError("nonfinite energy")
    return dict(import_J=energy, external_force_N=power_W/c,
                stored_mass_equivalent_kg=energy/c**2)


def report():
    return dict(physical_success=False, external_light_1W_1s=radiation(1, 1),
                synthetic_normal_form=normal_form(),
                unit_mass_negative_damping=oscillator(10, 1),
                pais_eq2_unit_prefactor_ratio=10**33//(10**7)**3,
                r16_internal_pair=shapes(), r25_rod=material(),
                illustrative_r32_budget=budget(1, .9, .2, .5),
                r32_phase_counterexample=phase_counterexample(), phase_fit=phase_fit())


if __name__ == '__main__':
    print(json.dumps(report(), default=str, allow_nan=False, indent=2))
