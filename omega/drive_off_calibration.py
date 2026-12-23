"""MAG-GRAV drive-off calibration, costed joint observations and force controls.

All decay readings have normalized units. A new gain nuisance applies only to
the separate drive-off control. Coupled experiments use the archived R32 model.
"""
from itertools import product, combinations
from functools import lru_cache
import math
import json
from fractions import Fraction
import numpy as np
from omega.phase_design import STATES
from omega.phase_robustness import ensemble, boxes
from metrology.weight_screen import fixture, screen

TIMES = tuple(range(25, 501, 5))
RATES = (0.8, 1.0, 1.2)
NOISE = 0.1000261
EPS = 1e-11


def energy_limits(amplitude):
    if not 0 <= amplitude < 1:
        raise ValueError('invalid pump amplitude tolerance')
    return 4*(1-amplitude)**2, 4*(1+amplitude)**2


@lru_cache(maxsize=1024)
def factors(t, jitter):
    if not (math.isfinite(t) and t > jitter >= 0):
        raise ValueError("invalid delay or jitter")
    return [(math.exp(-.004*u*(t+jitter)), math.exp(-.004*u*(t-jitter))) for u in RATES]


def gap(t, amplitude, jitter=5., reference=None, noise=NOISE):
    """Minimum output separation conditional on mutually compatible references.

    If two hypotheses share the same initial read, their possible true energies
    differ by at most twice its radius. For a slow and fast decay with factors
    l > h, minimize l*x-h*y at x=Emin, y=min(Emax,Emin+2*radius).
    If l<=h the minimizing endpoint can differ, and overlap is unavoidable.
    """
    if not math.isfinite(noise) or noise < 0 or (reference is not None and
            not (math.isfinite(reference) and reference >= 0)):
        raise ValueError("invalid noise bound")
    low, high = energy_limits(amplitude)
    delta = high-low if reference is None else min(high-low, 2*reference)
    def worst(l, h):
        x = low if l > h else high-delta
        return l*x-h*(x+delta)-2*noise
    return min(worst(a[0], b[1]) for a, b in combinations(factors(t, jitter), 2))


def design(amplitude, reference=None, jitter=5., noise=NOISE):
    margin, t = max((gap(t, amplitude, jitter, reference, noise), t) for t in TIMES)
    return dict(delay=t, margin=margin, separated=bool(margin > EPS), reference=reference)


def compatible(t, amplitude, tail, *, initial=None, radius=None, jitter=5., noise=NOISE):
    if ((initial is None) != (radius is None) or not math.isfinite(tail)
            or not math.isfinite(noise) or noise < 0):
        raise ValueError("invalid observation")
    low, high = energy_limits(amplitude)
    if initial is not None:
        if not math.isfinite(initial) or not math.isfinite(radius) or radius < 0:
            raise ValueError("invalid initial observation")
        low, high = max(low, initial-radius), min(high, initial+radius)
    if high < low-EPS:
        return []
    return [u for u, (a, b) in zip(RATES, factors(t, jitter))
            if low*a-noise-EPS <= tail <= high*b+noise+EPS]


def frontier(amplitude):
    if not design(amplitude, 0.)['separated']:
        return None
    if design(amplitude)['separated']:
        return 'unneeded'
    a, b = 0., 4.
    for _ in range(50):
        mid = (a+b)/2
        if design(amplitude, mid)['separated']:
            a = mid
        else:
            b = mid
    return a


def verify_calibration(plan, amplitude):
    t, r = plan['delay'], plan['reference']
    if not plan['separated'] or r is None:
        raise ValueError('requires a separated paired plan')
    trials = 0
    for u, bias, time, s, q in product(RATES, np.linspace(-amplitude, amplitude, 17),
                                        np.linspace(-5, 5, 11), (-1, 0, 1), (-1, 0, 1)):
        e = 4*(1+bias)**2
        tail = e*math.exp(-.004*u*(t+time))+s*NOISE
        if compatible(t, amplitude, tail, initial=e+q*r, radius=r) != [u]:
            raise ArithmeticError('calibration replay failed')
        trials += 1
    return trials


def coupled_replay(plan, lo, hi, calibration, seed=966501):
    """Test the actual paired decoder, including its extra acquisition charge."""
    from axiom_gtc.interval_policy import choose
    from omega.phase_policy import RADII
    rng = np.random.default_rng(seed)
    errors = rng.uniform(-1, 1, (32, 3))*[.06, .02, 5.]
    prediction, residual = ensemble(errors, .02)
    # Separate drive-off experiment. No dependence on the coupled perturbations.
    shifts = rng.uniform(-1, 1, size=(len(errors), 2))*[.02, 5.]
    totals = dict(paths=0, failed=0, paired_nodes=0, max_cost=0)
    for i, (_, rate) in enumerate(STATES):
        for j, (bias, dt) in enumerate(shifts):
            def go(node, live, cost):
                a = node['action']
                if a == 128:
                    totals['paired_nodes'] += 1
                    radius = calibration['reference']
                    t = calibration['delay']
                    e = 4*(1+bias)**2
                    late = e*math.exp(-.004*rate*(t+dt))
                    observations = []
                    for s, q in product((-1, 0, 1), repeat=2):
                        matches = compatible(t, .02, late+s*NOISE, initial=e+q*radius, radius=radius)
                        if len(matches) != 1:
                            raise ArithmeticError('composite reading did not uniquely identify damping')
                        observations.append(RATES.index(matches[0]))
                    cost += 2
                else:
                    observations = [round(1e7*float(prediction[a, j, i]))+s*(RADII[a]-11+250)
                                    for s in (-1, 0, 1)]
                    cost += 1
                for y in observations:
                    keep = {state for state in live if lo[a, state] <= y <= hi[a, state]}
                    if i not in keep or len(keep) == 1:
                        totals['paths'] += 1
                        totals['failed'] += int(keep != {i})
                        totals['max_cost'] = max(totals['max_cost'], cost)
                    else:
                        go(choose(node, sum(1 << k for k in keep)), keep, cost)
            go(plan['policy'], set(range(len(STATES))), 0)
    if totals['max_cost'] > plan['cost']:
        raise ArithmeticError('acquisition budget exceeded')
    return dict(seed=seed, draws=len(errors), residual=residual, **totals)


def check_experiment():
    from axiom_gtc.interval_policy import solve, replay
    # A two-read calibration is one composite action at cost 2. Its output
    # is the loss index only after the actual paired readings identify it.
    best = design(.02, .001)
    trials = verify_calibration(best, .02)
    grid = np.array(list(product((-1, 0, 1), repeat=3)))*[.06, .02, 5.]
    coupled, residual = ensemble(grid, .04)
    lo, hi = boxes(coupled, 250, guard=True)
    label = np.array([RATES.index(loss) for _, loss in STATES])
    lo = np.vstack([lo, label])
    hi = np.vstack([hi, label])
    costs = [1]*128+[2]
    attempts = []
    for depth in (2, 3):
        q = solve(lo, hi, costs, depth=depth, budget=2000000)
        if q['status'] == 'solved':
            check = replay(lo, hi, costs, q['policy'], depth=depth)
            if check['cost'] != q['cost']:
                raise ArithmeticError('replay cost mismatch')
            q.update(checked=check)
        attempts.append(q)
    if attempts[-1]['status'] != 'solved':
        raise ArithmeticError('no bounded plan to check')
    fresh = coupled_replay(attempts[-1], lo, hi, best)
    return dict(paired=best, calibration_trials=trials, designs=attempts, ledger=residual, fresh=fresh)


def force_controls():
    # Compare an apparent 100 microNewton signal with an equal momentum change.
    d = fixture(100)
    for i, e in enumerate(d['active']['endpoints']):
        e['momentum_Ns'] = str(Fraction(e['momentum_Ns'])-Fraction(i, 10000))
    null, positive, correction = screen(**fixture()), screen(**fixture(100)), screen(**d)
    if not (correction['differential_uN'] == null['differential_uN'] and
            Fraction(positive['differential_uN'][0]) > 0):
        raise ArithmeticError('failed momentum or positive control')
    return dict(synthetic=True, zero=null, injection=positive, compensated=correction,
                physical_success=False)


def run():
    return dict(sensitivity=[dict(amplitude=a, paired_radius_limit=frontier(a),
                       grid=[design(a, ref) for ref in (None, .1, .01, .005, .001, 0.)])
                       for a in (0., .001, .005, .01, .02, .05)],
                experiment=check_experiment(), forces=force_controls())


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
